# Entrega 3 - Palmerpenguins. Ejecutar desde la carpeta que contiene este archivo.
# install.packages(c("MASS", "rpart", "randomForest"))
# Datos y particion: archivos oficiales de EVA, incluidos en materiales/.
stopifnot(all(vapply(c("MASS","rpart","randomForest"), requireNamespace, logical(1), quietly=TRUE)))
options(stringsAsFactors=FALSE, digits=10)
dir.create("resultados", showWarnings=FALSE)
dir.create("figuras", showWarnings=FALSE)
sink("resultados/ejecucion.txt", split=TRUE)
cat("PALMERPENGUINS - analisis reproducible\n")
set.seed(12234)
d <- read.csv("materiales/penguins.csv", na.strings=c("NA",""))
d$id_archivo <- seq_len(nrow(d))
d <- d[!is.na(d$bill_length_mm), ]
d$id_limpio <- seq_len(nrow(d))
d$species <- factor(d$species, levels=c("Adelie","Chinstrap","Gentoo"))
d$gentoo <- as.integer(d$species=="Gentoo")
d$sex <- factor(ifelse(is.na(d$sex), "sin_dato", d$sex), levels=c("female","male","sin_dato"))
idx <- read.csv("materiales/indices.csv")$x
stopifnot(nrow(d)==342, length(idx)==274, !anyDuplicated(idx), all(idx %in% seq_len(nrow(d))))
tr <- d[idx, ]; te <- d[-idx, ]
stopifnot(nrow(te)==68, !anyNA(d[,c("bill_length_mm","bill_depth_mm","flipper_length_mm","body_mass_g")]))
write.csv(data.frame(id_limpio=d$id_limpio, conjunto=ifelse(d$id_limpio %in% idx,"train","test")),"resultados/particion.csv",row.names=FALSE)
cat("Composicion:\n"); print(table(d$species, ifelse(d$id_limpio %in% idx,"train","test")))
cat("Sexo sin dato:\n"); print(table(ifelse(d$id_limpio %in% idx,"train","test"),d$sex))
set.seed(12234); idx_semilla <- sort(sample(nrow(d),274))
cat("Indices oficiales iguales a semilla de letra:",identical(as.integer(idx),as.integer(idx_semilla)),"\n")
metrics <- data.frame()
record <- function(name, p, q, binary=FALSE) {
 y <- if(binary) tr$gentoo else tr$species; z <- if(binary) te$gentoo else te$species
 metrics <<- rbind(metrics,data.frame(modelo=name, errores_train=sum(p!=y),n_train=length(y),porcentaje_train=100*mean(p!=y),errores_test=sum(q!=z),n_test=length(z),porcentaje_test=100*mean(q!=z)))
 write.csv(as.data.frame.matrix(table(real=y,predicho=p)),paste0("resultados/confusion_",name,"_train.csv"))
 write.csv(as.data.frame.matrix(table(real=z,predicho=q)),paste0("resultados/confusion_",name,"_test.csv"))
}
# 1-3. Regresion logistica binaria: ajuste solamente en train.
logit <- glm(gentoo ~ bill_depth_mm, family=binomial(),data=tr)
p <- predict(logit,tr,type="response"); q <- predict(logit,te,type="response")
record("logistica",as.integer(p>=.5),as.integer(q>=.5),TRUE)
cat("\nLogistica:\n"); print(summary(logit)); cat("Umbral mm:",-coef(logit)[1]/coef(logit)[2],"\n")
bad_tr <- (p>=.5) != as.logical(tr$gentoo); bad_te <- (q>=.5) != as.logical(te$gentoo)
bad <- rbind(cbind(tr[bad_tr,],conjunto="train",prob=p[bad_tr]),cbind(te[bad_te,],conjunto="test",prob=q[bad_te]))
write.csv(bad,"resultados/errores_logistica.csv",row.names=FALSE); print(bad)
# 4-5. LDA unidimensional, desarrollo manual con varianza agrupada insesgada.
mu <- tapply(tr$bill_depth_mm,tr$gentoo,mean); nn <- table(tr$gentoo)
vv <- tapply(tr$bill_depth_mm,tr$gentoo,var)
s2 <- sum((nn-1)*vv)/(sum(nn)-2); prior <- nn/sum(nn)
cut <- mean(mu)-s2/(mu[2]-mu[1])*log(prior[2]/prior[1])
cat("\nLDA 1D: medias, n, varianzas, s2, prior, umbral\n"); print(list(mu=mu,n=nn,var=vv,s2=s2,prior=prior,umbral=cut))
pred1 <- function(x) as.integer((x*(mu[2]-mu[1])/s2-(mu[2]^2-mu[1]^2)/(2*s2)+log(prior[2]/prior[1]))>=0)
record("LDA_1D",pred1(tr$bill_depth_mm),pred1(te$bill_depth_mm),TRUE)
stopifnot(all(pred1(te$bill_depth_mm)==as.integer(as.character(predict(MASS::lda(factor(gentoo)~bill_depth_mm,data=tr),te)$class))))
# 6-7. LDA 2D: x=ala, y=longitud del pico. Matriz entregada y sensibilidad.
vars2 <- c("flipper_length_mm","bill_length_mm")
means <- t(vapply(levels(tr$species),function(k)colMeans(tr[tr$species==k,vars2]),numeric(2)))
colnames(means) <- vars2
pri <- prop.table(table(tr$species))
centered <- as.matrix(tr[,vars2])-means[as.integer(tr$species),]
Sigma_letra <- matrix(c(42.651738,8.547301,8.547301,8.521055),2,2)
Sigma_cov <- crossprod(centered)/(nrow(tr)-1)
Sigma_pool <- crossprod(centered)/(nrow(tr)-nlevels(tr$species))
cat("\nLDA 2D:\n"); print(means); print(pri); print(Sigma_cov); print(Sigma_pool)
cat("Diferencia maxima con matriz impresa:",max(abs(Sigma_cov-Sigma_letra)),"\n")
W <- means %*% solve(Sigma_letra)
b <- -.5*rowSums(W*means)+log(as.numeric(pri))
pred2 <- function(new) factor(levels(tr$species)[max.col(sweep(as.matrix(new[,vars2])%*%t(W),2,b,"+"),ties.method="first")],levels=levels(tr$species))
record("LDA_2D_letra",pred2(tr),pred2(te))
lda_std <- MASS::lda(species~flipper_length_mm+bill_length_mm,data=tr)
record("LDA_2D_estandar",predict(lda_std,tr)$class,predict(lda_std,te)$class)
pairs <- combn(3,2)
lines <- do.call(rbind,lapply(seq_len(ncol(pairs)),function(j){k<-pairs[1,j]; l<-pairs[2,j]; z<-W[k,]-W[l,]; c0<-b[k]-b[l]; data.frame(par=paste(rownames(means)[c(k,l)],collapse=" / "),A=z[1],B=z[2],C=c0,pendiente=-z[1]/z[2],ordenada=-c0/z[2])}))
write.csv(lines,"resultados/rectas_LDA.csv",row.names=FALSE); print(lines)
# 8-10. Arboles CART con Gini. Elegir profundidad por CV estratificada solo en train.
vars5 <- c("bill_length_mm","bill_depth_mm","flipper_length_mm","body_mass_g","sex")
f2 <- reformulate(vars2,"species"); f5 <- reformulate(vars5,"species")
set.seed(20261201)
fold <- integer(nrow(tr))
for(k in levels(tr$species)) { ii<-which(tr$species==k); fold[ii]<-sample(rep(1:5,length.out=length(ii))) }
write.csv(data.frame(id_limpio=tr$id_limpio,fold=fold),"resultados/folds.csv",row.names=FALSE)
cart <- function(data,formula,depth,weights=NULL) {
 if(is.null(weights)) weights <- rep(1,nrow(data))
 data$.peso <- weights
 rpart::rpart(formula,data=data,weights=.peso,method="class",parms=list(split="gini"),control=rpart::rpart.control(cp=0,minsplit=6,minbucket=2,maxdepth=depth,xval=0))
}
select_tree <- function(formula,label) {
 e<-sapply(1:8,function(dep)sapply(1:5,function(v){m<-cart(tr[fold!=v,],formula,dep); mean(predict(m,tr[fold==v,],type="class")!=tr$species[fold==v])}))
 avg<-colMeans(e); se<-apply(e,2,sd)/sqrt(5); j<-which.min(avg); depth<-which(avg<=avg[j]+se[j])[1]
 cv<-data.frame(depth=1:8,error=avg,se=se,seleccionado=1:8==depth)
 write.csv(cv,paste0("resultados/cv_",label,".csv"),row.names=FALSE)
 cat("\nCV",label,"profundidad elegida",depth,"\n"); print(cv)
 model<-cart(tr,formula,depth); print(model); record(label,predict(model,tr,type="class"),predict(model,te,type="class")); model
}
t2<-select_tree(f2,"CART_2D"); t5<-select_tree(f5,"CART_5")
# 11. Bagging y RF: 500 arboles fijados antes de consultar test.
set.seed(7401)
bag<-randomForest::randomForest(f5,data=tr,ntree=500,mtry=5,nodesize=1,importance=TRUE)
set.seed(7402)
rf<-randomForest::randomForest(f5,data=tr,ntree=500,mtry=2,nodesize=1,importance=TRUE)
record("bagging",predict(bag,tr),predict(bag,te)); record("random_forest",predict(rf,tr),predict(rf,te))
cat("\nErrores OOB bagging y RF:",tail(bag$err.rate[,1],1),tail(rf$err.rate[,1],1),"\n")
# SAMME estandar: alpha=log((1-error)/error)+log(K-1), sin factor 1/2.
# El factor 1/2 en la diapositiva no se usa en esta parametrizacion multiclase.
samme <- function(data,M=200) {
 weights<-rep(1/nrow(data),nrow(data)); models<-list(); alpha<-numeric(); K<-nlevels(data$species)
 for(m in seq_len(M)) {
  h<-cart(data,f5,1,weights); ph<-predict(h,data,type="class"); miss<-ph!=data$species; err<-sum(weights*miss)
  if(err>=1-1/K-1e-12) break
  a<-log((1-max(err,1e-12))/max(err,1e-12))+log(K-1)
  models[[length(models)+1]]<-h; alpha<-c(alpha,a)
  if(err<1e-12) break
  lw<-log(weights)+a*miss; weights<-exp(lw-max(lw)); weights<-weights/sum(weights)
 }
 list(models=models,alpha=alpha,levels=levels(data$species))
}
samme_path <- function(model,new) {
 score<-matrix(0,nrow(new),length(model$levels)); out<-matrix(NA_integer_,nrow(new),length(model$alpha))
 for(m in seq_along(model$alpha)) { p<-as.integer(predict(model$models[[m]],new,type="class")); score[cbind(seq_len(nrow(new)),p)]<-score[cbind(seq_len(nrow(new)),p)]+model$alpha[m]; out[,m]<-max.col(score,ties.method="first") }
 out
}
Ms<-c(10,25,50,100,200)
cvb<-sapply(1:5,function(v){fit<-samme(tr[fold!=v,],max(Ms)); pa<-samme_path(fit,tr[fold==v,]); sapply(Ms,function(m)mean(pa[,min(m,ncol(pa))]!=as.integer(tr$species[fold==v])))})
avg<-rowMeans(cvb); se<-apply(cvb,1,sd)/sqrt(5); jj<-which.min(avg); M<-Ms[which(avg<=avg[jj]+se[jj])[1]]
write.csv(data.frame(M=Ms,error=avg,se=se,seleccionado=Ms==M),"resultados/cv_boosting.csv",row.names=FALSE)
boost<-samme(tr,M); pp<-samme_path(boost,tr); qq<-samme_path(boost,te)
record("SAMME",factor(levels(tr$species)[pp[,ncol(pp)]],levels=levels(tr$species)),factor(levels(tr$species)[qq[,ncol(qq)]],levels=levels(tr$species)))
cat("\nBoosting M elegido:",M,"iteraciones efectivas",length(boost$alpha),"\n"); print(data.frame(M=Ms,error=avg,se=se))
# 12. Importancia OOB por permutacion (sin escalar) y Gini. No usar test para seleccionar.
imp<-data.frame(variable=rownames(randomForest::importance(rf)),permutacion=randomForest::importance(rf,type=1,scale=FALSE)[,1],gini=randomForest::importance(rf,type=2)[,1])
imp<-imp[order(-imp$permutacion),]; write.csv(imp,"resultados/importancia_RF.csv",row.names=FALSE); print(imp)
write.csv(metrics,"resultados/errores.csv",row.names=FALSE); print(metrics)
# Figuras vectoriales. Regiones efectivas LDA: argmax de tres discriminantes.
cols<-c("#D26945","#7060A5","#2A8F91")
gr<-expand.grid(flipper_length_mm=seq(170,235,length.out=500),bill_length_mm=seq(30,61,length.out=400))
plot_regions<-function(pred,title,showlines=FALSE){
 image(seq(170,235,length.out=500),seq(30,61,length.out=400),matrix(as.integer(pred),500,400),col=adjustcolor(cols,.18),xlab="Largo del ala (mm)",ylab="Largo del pico (mm)",main=title)
 if(showlines) for(j in 1:nrow(lines)) abline(lines$ordenada[j],lines$pendiente[j],col="gray45",lty=2)
 points(d$flipper_length_mm,d$bill_length_mm,col=cols[as.integer(d$species)],pch=ifelse(d$id_limpio %in% idx,16,1),cex=.55)
 legend("topleft",legend=levels(d$species),col=cols,pch=16,bty="n",cex=.8)
}
pdf("figuras/fronteras.pdf",width=10,height=4.5); par(mfrow=c(1,2),mar=c(4,4,3,1)); plot_regions(pred2(gr),"LDA: regiones de decision",TRUE); plot_regions(predict(t2,gr,type="class"),"CART: regiones de decision"); dev.off()
pdf("figuras/arboles.pdf",width=10,height=5); par(mfrow=c(1,2),xpd=NA); plot(t2,uniform=TRUE,margin=.12,main="CART con dos medidas"); text(t2,use.n=TRUE,all=TRUE,cex=.7); plot(t5,uniform=TRUE,margin=.12,main="CART con medidas y sexo"); text(t5,use.n=TRUE,all=TRUE,cex=.7); dev.off()
pdf("figuras/logistica.pdf",width=7,height=3.8); xx<-seq(12,22,length.out=400); plot(xx,predict(logit,data.frame(bill_depth_mm=xx),type="response"),type="l",lwd=2,col=cols[3],xlab="Profundidad del pico (mm)",ylab="Probabilidad de Gentoo"); abline(h=.5,lty=3); abline(v=c(-coef(logit)[1]/coef(logit)[2],cut),col=c("black",cols[1]),lty=c(2,3)); points(d$bill_depth_mm,d$gentoo,pch=16,cex=.4,col=adjustcolor(cols[as.integer(d$species)],.5)); legend("topright",c("Logistica","LDA 1D"),lty=c(2,3),col=c("black",cols[1]),bty="n"); dev.off()
pdf("figuras/evolucion.pdf",width=10,height=4); par(mfrow=c(1,2),mar=c(4,4,2,1)); plot(1:500,100*rf$err.rate[,1],type="l",col=cols[3],xlab="Numero de arboles",ylab="Error OOB (%)",main="Agregacion bootstrap"); lines(1:500,100*bag$err.rate[,1],col=cols[1]); legend("topright",c("RF","Bagging"),col=cols[c(3,1)],lty=1,bty="n"); plot(seq_len(ncol(pp)),100*colMeans(pp!=as.integer(tr$species)),type="l",col=cols[3],ylim=c(0,max(100*colMeans(qq!=as.integer(te$species)))),xlab="Numero de stumps",ylab="Error (%)",main="SAMME (M elegido por CV)"); lines(seq_len(ncol(qq)),100*colMeans(qq!=as.integer(te$species)),col=cols[1]); legend("topright",c("Train","Test descriptivo"),col=cols[c(3,1)],lty=1,bty="n"); dev.off()
pdf("figuras/importancia.pdf",width=7,height=3.8); par(mar=c(4,10,2,1)); barplot(rev(100*imp$permutacion),names.arg=rev(imp$variable),horiz=TRUE,las=1,col=cols[3],xlab="Aumento medio del error OOB (p.p.)"); dev.off()
cat("\nSESSION INFO\n"); print(sessionInfo()); sink()
saveRDS(list(logit=logit,LDA=list(W=W,b=b,Sigma=Sigma_letra),CART2=t2,CART5=t5,bag=bag,rf=rf,boost=boost),"resultados/modelos.rds")
