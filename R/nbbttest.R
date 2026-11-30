nbbttest<-function(seq_count, 
                   nci, 
                   sample1, 
                   sample2,
                   colors="bluered", 
                   pcolor,
                   sides="both",
                   comparison,
                   tree="both",
                   trmethod="euclidean",
                   colclass=NULL,
                   rowclass=NULL, 
                   annotation_row,
                   annotation_col,
                   padjust_methods="fdr",
                   fdr=0.05,
                   heatmap, 
                   normal,
                   levels, 
                   path,
                   filename,
                   wth=40,
                   hth=15,
                   ctrw = 2,
                   ctrc = 2){

heatmap<-tolower(heatmap)

Normal=tolower(normal)



RNAseq<-seq_count[[1]]
atacseq<-seq_count[[2]]
RNAseq2<-seq_count[[3]]
CRISPRseq<-seq_count[[4]]
nanostring<-seq_count[[5]]
comp1<-comparison[[1]]
comp2<-comparison[[2]]
comp3<-comparison[[3]]
comp4<-comparison[[4]]
comp5<-comparison[[5]]

colr<-colorRampPalette(pcolor)(50)
#############################################################################
#    RNA-seq data
# RNA-seq data are generally obtained from STAR mapping RNA-seq
# reads on referece genome at gene level
############################################################################


if(length(dim(RNAseq))!=0){
Nci<-nci[1]
r1<-sample1[1]
r2<-sample2[1]
r<-r1+r2
ann_row<-annotation_row[[1]]
ann_col<-annotation_col[[1]]
Colclass<-colclass[[1]]
Rowclass<-rowclass[[1]]
Levels<-tolower(levels[1])
if(is.element(Levels,c("rna","rnaseq","rna-seq","rna.seq"))){
Level<-"RNA"
}else{
stop("no level is given in RNA-seq data")
}

data1<-apply(RNAseq[,-c(1:Nci)],2,as.numeric, na.rm=TRUE)
data2<-cbind(as.data.frame(RNAseq[,c(1:Nci)]),data1)
colnames(data2)<-colnames(RNAseq)

if(Normal[1]=="deseq2"){
data2<-DESeq2_datanormalized(countdata=data2,nci=Nci,r1=r1,r2=r2,group=comp1)
normal<-"yes"
}



res<-mbetattest(X=data2, 
                nci=Nci, 
                na=r1, 
                nb=r2, 
                alpha=0.5, 
                norm=normal, 
                side=sides, 
                level=Level,
                padjust_methods="TX",
                C=1.222
                )
if(Nci<=1){
NCI<-Nci+1
}else{
NCI<-Nci
}
ncol1<-ncol(res)
res1<-res[,-c((ncol1-5):ncol1)]
ncol2<-ncol(res1)
res2<-res1[,c((ncol2-c(r1+r2)):ncol2)]
ncol3<-ncol(res2)
mean1<-apply(res2[,c(1:r1)],1, mean)
mean2<-apply(res2[,c(c(r1+1):ncol3)],1, mean)

Lg2FC<-log2((mean1+0.05)/(mean2+0.05))
res$log2FC<-Lg2FC

filename1<-filename[[1]]
fname11=paste(filename1,comp1[1],comp1[2],"NBBttest_result.csv",sep="_")
write.csv(res,file=paste(path,fname11,sep="/"))
fname12=paste(filename1,comp1[1],comp1[2],"QC_heatmap.pdf",sep="_")

pdf(file = paste(path,fname12,sep="/"), width = 15, height = 15)

QC(dat=data2, nci=Nci, method = "heatmap", colBarColor=Colclass,log = "log")

dev.off()

if(c(r1+r2)<=10){
fname13=paste(filename1,comp1[1],comp1[2],"QC_twoway_scatterplot.pdf",sep="_")

pdf(file = paste(path,fname13,sep="/"), width = 25, height = 25)
 
#QC(dat=data2, nci=Nci, S1=comp1[1], S2=comp1[2], method="plot", log="log")
QC(dat=data2, nci=Nci, method = "pair", log = "log")

dev.off()
}

fname14=paste(filename1,comp1[1],comp1[2],"PCAplot.pdf",sep="_")

pdf(file = paste(path,fname14,sep="/"), width = 15, height = 15)
 
#QC(dat=data2, nci=Nci, S1=comp1[1], S2=comp1[2], method="plot", log="log")
g_level=rep(comp1,c(r1,r2))
pp<-QC(dat=data2, nci=Nci, method = "PCA", g_level=g_level)
print(pp)

dev.off()


r<-r1+r2
n<-ncol(res)
m<-Nci+r+6
if(n>m){
Nci<-Nci+1
}

sample_a1<-colnames(data2)[Nci+1] #name of the first sample in conidition 1
sample_an<-colnames(data2)[Nci+r1] #name of the end sample in condition 1
sample_b1<-colnames(data2)[Nci+r1+1] #name of the first sample in condition 2
sample_bn<-colnames(data2)[Nci+r1+r2] # name of the last sample in condition 2

sample_length<-mean(nchar(sample_a1),nchar(sample_an),nchar(sample_b1),
                    nchar(sample_bn)) # average length of r sample names
if(r<=10){
  if(sample_length<=10){
  clangles<-0
  cangles<-"0"
  }else if(sample_length>10&&sample_length<=20){
    clangles<-90 
    cangles<-"90"
  }else{
    clangles<-45 
    cangles<-"45"
  }
}else{
  if (sample_length<=10){
    clangles<-90
    cangles<-"90"
  }else{
    clangles<-45
    cangles<-"45"
  }
}

clname<-tolower(colnames(res))
ind1<-is.element(clname,c("gene_id","geneid","gene.id","gene_ID","Gene_ID", "ID","id","gene.ID","GeneID"))
IDcola<-which(ind1==TRUE)
clname[ind1]<-"Gene_ID"
ind2<-is.element(clname,c("gene","gene_symbol","gene.symbol","symbol","gene.name","gene_name"))
IDcola<-which(ind2==TRUE)
clname[ind2]<-"Gene"
IDcolb<-which(ind2==TRUE)

colnames(res)<-clname

Gene<-res$Gene
gene<-unique(Gene)

if(length(Gene)==length(gene)){
row.names(res)<-Gene
if(length(dim(ann_row))!=0){
row.names(ann_row)<-Gene
}
IDcol=IDcolb
}else{


row.names(res)<-res$Gene_ID
if(length(dim(ann_row))!=0){
row.names(ann_row)<-res$Gene_ID
}
IDcol=IDcola
}

DE_res<-subset(res,res$padj<fdr)
dn<-nrow(DE_res)


if(dn>=5){

rowlab<-ifelse(dn>=5&&dn<=100, "yes", "no")
Rowlab<-ifelse(dn>=5&&dn<=100, T, F)
rowLab<-ifelse(dn>=5&&dn<=100, TRUE, FALSE)

if(heatmap[1]=="myheatmap"){

m<-nrow(res)

if(length(Rowclass)!=0){

clname<-colnames(res)
ind<-is.element(clname,Rowclass)
j<-which(ind==T)
class_row<-res[,j]


k<-length(levels(factor(class_row)))
factors<-levels(factor(class_row))
cols_branches<-rainbow(k)
classrow<-rep(NA,m)

for(i in 1:m){
   for(j in 1:k){
    if(class_row[i]==factors[j]){
    classrow[i]<-cols_branches[j]
      }
    }
  }

}else{
classrow<-NULL
}

res$selection<-0
res$selection[which(res$pvalue < 0.05)] = 1

fname14=paste(filename1,comp1[1],comp1[2], "NBBttest_myheatmap.pdf",sep="_")
pdf(file = paste(path,fname14,sep="/"), width = wth[1], height = hth[1])
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,5.5,3.5,3.5))
par(oma=c(1,1,1,1))

myheatmap(dat=res, 
           IDcol=IDcol, 
           nci=Nci, 
           r=r, 
           r1=r1,
           r2=r2, 
           colrs=colors, 
           clcex = 1.8,
           tree=tree,
           method=trmethod,
           ky = 1.0,
           rowBarColor=Rowclass,
           colBarColor=Colclass, 
           labrow=rowlab, 
           labcol="yes", 
           rsort="yes", 
           adjrow=c(0.3, 0.0 ), 
           adjcol = c(0.5, 1.5), 
           rwangle=0, 
           clangle=clangles,
           maptitle=paste("differential expression of ",dn,"genes between", 
                            comp1[1],"and",comp1[2]))

dev.off()


if(dn>100){
res.sort<-res[order(res$padj),]
res.sort100<-res.sort[c(1:100),]

fname15=paste(filename1,comp1[1],comp1[2],"NBBttest_100_top_DEgenes_myheatmap.pdf",sep="_")
pdf(file = paste(path,fname15,sep="/"), width = wth[2], height = hth[2])
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,5.5,3.5,25))
par(oma=c(1,1,1,23))
par(cex.main=2.5)

myheatmap(res.sort100, 
           IDcol=IDcol, 
           nci=Nci, 
           r=r, 
           r1=r1,
           r2=r2, 
           colrs=colors, 
           rwcex = 3.5,
           clcex = 3.5,
           tree=tree,
           method=trmethod,
           ky = 1.0,
           rowBarColor=Rowclass,
           colBarColor=Colclass, 
           labrow="yes", 
           labcol="yes", 
           rsort="yes", 
           adjrow=c(0.0, 0.0 ), 
           adjcol = c(0.5, 1.5), 
           rwangle=0, 
           clangle=clangles,
           maptitle=paste("differential expression of top 100DE genes between", 
                            comp1[1],"and",comp1[2]))
dev.off()

}

}else if(heatmap[1]=="myheatmap2"){

m<-nrow(res)
if(length(Rowclass)!=0){

clname<-colnames(res)
ind<-is.element(clname,Rowclass)
j<-which(ind==T)
class_row<-res[,j]


k<-length(levels(factor(class_row)))
factors<-levels(factor(class_row))
cols_branches<-rainbow(k)
classrow<-rep(NA,m)

for(i in 1:m){
   for(j in 1:k){
    if(class_row[i]==factors[j]){
    classrow[i]<-cols_branches[j]
      }
    }
  }

}else{
classrow<-NULL
}


rowlab<-ifelse(dn>10&&dn<=100, "yes", "no")

res$selection<-0
res$selection[which(res$pvalue < 0.05)] = 1


fname16=paste(filename1,comp1[1],comp1[2],"NBBttest_myheatmap2.pdf",sep="_")
pdf(file = paste(path,fname16,sep="/"), width = wth[1], height = hth[1])
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,5.5,3.5,1.2))
par(oma=c(7,1,1,13))
par(cex.main=2.5)
myheatmap2(dat=res,
             IDcol = IDcol,
             nci = Nci,
             r=r,
             colrs = colors,
             rwcex = 3.0,
             clcex = 3.5,
             x = 10,
             tree = tree,
             method = trmethod,
             ky = 1.5,
             rowBarColor = Rowclass,
             colBarColor = Colclass,
             labrow = rowlab,
             labcol = "yes",
             rsort = "yes",
             adjrow = c(0.2, 0.0),
             adjcol = c(0.5, 1.5) ,
             rwangle = 0,
             clangle = clangles,
             maptitle = paste("differential expression of", dn,"genes between", 
                                comp1[1],"and",comp1[2])
             )

dev.off()

if(dn>=100){

res.sort<-res[order(res$pvalue),]
res.sort100<-res.sort[c(1:100),]

fname17=paste(filename1,comp1[1],comp1[2],"NBBttest_100_top_DEgenes_myheatmap2.pdf",sep="_")
pdf(file = paste(path,fname17,sep="/"), width = wth[2], height = hth[2])
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,5.5,3.5,15))
par(oma=c(1,1,1,13))
par(cex.main=2.5)

myheatmap2(dat=res.sort100,
             IDcol = IDcol,
             nci = Nci,
             r=r,
             colrs = colors,
             rwcex = 3.0,
             clcex = 3.5,
             x = 10,
             tree = tree,
             method = trmethod,
             ky = 1.5,
             rowBarColor = Rowclass,
             colBarColor = Colclass,
             labrow = "yes",
             labcol = "yes",
             rsort = "yes",
             adjrow = c(0.2, 0.0),
             adjcol = c(0.5, 1.5) ,
             rwangle = 0,
             clangle = clangles,
             maptitle = paste("differential expression of top 100DE genes between", 
                                comp1[1],"and",comp1[2])
             )
dev.off()

}



}else if(heatmap[1]=="pheatmap"){


DE_res<-subset(res,res$pvalue<0.05)
#DE_res<-subset(res,res$padj<0.05)

res1<-as.matrix(DE_res[,c((1+Nci):(Nci+r))])

row.names(ann_col)<-colnames(res1)

rowlab<-ifelse(dn>10&&dn<=100, T, F)

  

if(length(ann_row)!=0){

cn<-length(ann_row)
class_data<-matrix(NA,dn,cn)
clname<-colnames(DE_res)
for(i in 1:cn){
ind<-is.element(clname,ann_row[i])
j<-which(ind==T)

class_data[,i]<-DE_res[,j]

}


res$selection<-0
res$selection[which(res$pvalue < 0.05)] = 1

#res$selection[which(res$padj<0.05)] = 1

DE_ann_row<-data.frame(class_data)
colnames(DE_ann_row)<-ann_row
row.names(DE_ann_row)<-row.names(DE_res)

}else{

tv<-DE_res$tv

TV<-rep("Down",length(tv))
for(i in 1:length(tv)){
 if(tv[i]>0){
TV[i]<-"Up"
}
}

DE_ann_row <-data.frame(class=TV)

row.names(DE_ann_row)<-row.names(DE_res)

}

if(tree=="both"){
cclust=TRUE
rclust=TRUE
}else if(tree=="row"){
cclust=FALSE
rclust=TRUE
}else if(tree=="culumn"){
cclust=TRUE
rclust=FALSE
}

fname18=paste(filename1,comp1[1],comp1[2],"NBBttest_pheatmap.pdf",sep="_")
pdf(file = paste(path,fname18,sep="/"))
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
#par(mar=c(7.5,5.5,3.5,1.2))
#par(oma=c(7,1,1,1))

p<-pheatmap(res1, 
         color=colr, 
         scale="row", 
         cluster_rows = rclust,
         cluster_cols=cclust, 
         clustering_distance_rows = trmethod,
         clustering_distance_cols = trmethod,
         angle_col=cangles, 
         annotation_col = ann_col, 
         annotation_row=DE_ann_row,
         show_rownames =Rowlab,
         fontsize = 5, 
#         fontsize_col =35,
         cutree_rows = ctrw,
         cutree_cols = ctrc,
         main = paste("differential expression of",dn, "DE genes between",comp1[1],
            "and",comp1[2])         
#         cellwidth=200
         )
    print(p)

dev.off()


if(dn>=100){

res.sort<-res[order(res$padj),]
res.sort100<-res.sort[c(1:100),]


res.sort100a<-res.sort100[,c((1+Nci):(Nci+r))]

row.names(res.sort100a)<-res.sort100$Gene


fname19=paste(filename1,comp1[1],comp1[2],"NBBttest_top_100DE",Level,"pheatmap.pdf",sep="_")
pdf(file = paste(path,fname19,sep="/"),height =15)
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,5.5,1.5,13))
par(oma=c(1,1,1,13))


p<-pheatmap(res.sort100a, 
         color=colr, 
         scale="row", 
         cluster_rows = rclust,
         cluster_cols=cclust, 
         clustering_distance_rows = trmethod,
         clustering_distance_cols = trmethod,
         angle_col=cangles, 
         annotation_col = ann_col, 
#         annotation_row=DE_ann_row,
         show_rownames =TRUE,
         fontsize = 5, 
#         fontsize_col =35,
         cutree_rows = ctrw,
         cutree_cols = ctrc,
         main = paste("differential expression of top100DE genes between", comp1[1],"and",comp1[2])
#          cellwidth=200
         )
    print(p)

dev.off()


}



}else if(heatmap[1]=="complexheatmap"){


res1<-DE_res[,c((1+Nci):(Nci+r))]
#row.names(res1)<-DE_res[,IDcol]

scale_rows<-function (x) 
{
    m = apply(x, 1, mean, na.rm = T)
    s = apply(x, 1, sd, na.rm = T)
    return((x - m)/s)
}

res2<-scale_rows(res1)

expr_col_fun = colorRamp2(c(-2, 0, 2), pcolor)
fname20=paste(filename1,comp1[1],comp1[2],"NBBttest_ComplexHeatmap.pdf",sep="_")

pdf(file = paste(path,fname20,sep="/"), width = wth[1], height = hth[1])

column_tree = hclust(dist(t(res2)))
column_order = column_tree$order


ht_opt(
    legend_title_gp = gpar(fontsize = 8, fontface = "bold"), 
    legend_labels_gp = gpar(fontsize = 8), 
    heatmap_column_names_gp = gpar(fontsize = 8),
    heatmap_column_title_gp = gpar(fontsize = 10),
    heatmap_row_title_gp = gpar(fontsize = 8)
)


if(length(ann_row)==0){
tv<-DE_res$tv

TV<-rep("-",length(tv))
for(i in 1:length(tv)){
 if(tv[i]>0){
TV[i]<-"+"
}
}

row_ha =  rowAnnotation(class = TV)


ht_list = Heatmap(res2, 
          name = "expression", 
          col = expr_col_fun, 
         show_row_names  = rowLab, 
          row_names_rot=0,
         column_names_rot=clangles,
         column_names_gp = grid::gpar(fontsize = 15),
         column_names_centered = TRUE,
         top_annotation =  ann_col, 
         left_annotation=row_ha,
         column_title = "Expression")

}else {

colset<-c("Greens","Red","Blue","Orange","Cyan")
colset2<-list(c("blue", "white", "red"), c("green", "white", "red"),c("orange","white","red"),
              c("cyan","white","red"),c("yellow","white","purple"))
colset3<-list(c("white", "red"), c("white","green"),c("white","orange"),
              c("white","cyan"),c("white","purple"))

class<-ann_row[[1]]
classname<-ann_row[[1]][[2]]
quant<-ann_row[[2]]

if(length(class)>0&length(quant)==0){

cn<-length(class)
class_data<-matrix(NA,dn,cn)
clname<-colnames(DE_res)
for(i in 1:cn){
ind<-is.element(clname,class[i])
j<-which(ind==T)

class_data[,i]<-DE_res[,j]

}

colnames(class_data)<-class

cn<-length(class)

class_data<-matrix(NA,dn,cn)
clname<-colnames(DE_res)
for(i in 1:cn){
ind<-is.element(clname,class[[i]])
j<-which(ind==T)
class_data[,i]<-DE_res[,j]
}
colnames(class_data)<-classname
if(length(class)==1){
row_ha = rowAnnotation(class = class_data[,1])
}else if(length(class)==2){

row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2])
names(row_ha)<-classname 
}else if(length(class)==3){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3])
names(row_ha)<-classname
}else if(length(class)==4){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3],X4=class_data[,4])
names(row_ha)<-classname
}else if(length(class)>4){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3],X4=class_data[,4],X5=class_data[,5])
names(row_ha)<-classname
}


ht_list = Heatmap(res2, 
          name = "expression", 
          col = expr_col_fun, 
          show_row_names  = rowLab, 
          row_names_rot=0,
          column_names_rot=clangles,
          column_names_gp = grid::gpar(fontsize = 15),
          column_names_centered = TRUE,
          top_annotation =  ann_col,         
          left_annotation=row_ha,
          column_title = "Expression")



 }else if(length(class)==0&length(quant)>0){


cn2<-length(quant)
pheno_data<-matrix(NA,dn,cn2)
pheno_col<-list()
for(i in 1:cn2){
ind<-is.element(clname,quant[i])
j<-which(ind==T)
pheno_data[,i]<-DE_res[,j]
if(min(pheno_data[,i])<0 && max(pheno_data[,i])>0){

pheno_col[[i]]<-colorRamp2(c(min(pheno_data[,i]), 0, max(pheno_data[,i])), colset2[[i]])

}else if(min(pheno_data[,i])>0){

pheno_col[[i]]<-colorRamp2(c(0,  max(pheno_data[,i])), colset3[[i]])

}else if(max(pheno_data[,i])<0){

pheno_col[[i]]<-colorRamp2(c(min(pheno_data[,i]),0), colset3[[i]])
}
}


ht_list = Heatmap(res2, 
          name = "expression", 
          col = expr_col_fun, 
         show_row_names  = rowLab, 
          row_names_rot=0,
         column_names_rot=clangles,
         column_names_gp = grid::gpar(fontsize = 15),
         column_names_centered = TRUE,
         top_annotation =  ann_col, 
         column_title = "Expression")
if(cn2==1){
 ht_list2= Heatmap(pheno_data[,i], name = quant[[1]], col = pheno_col[[1]],show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[1]])

}else{
for(i in 1:c(cn2-1)){
 ht_list2= Heatmap(pheno_data[,i], name = quant[[i]], col = pheno_col[[i]],show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[i]])+ 
       Heatmap(pheno_data[,cn2], name = quant[cn2], col = pheno_col[[cn2]], show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[cn2]]) 
    } 
}
 ht_list<-ht_list+ht_list2

     }else{

cn<-length(class)

class_data<-matrix(NA,dn,cn)
clname<-colnames(DE_res)
for(i in 1:cn){
ind<-is.element(clname,class[[i]])
j<-which(ind==T)
class_data[,i]<-DE_res[,j]
}
colnames(class_data)<-classname
if(length(class)==1){
row_ha = rowAnnotation(class = class_data[,1])
}else if(length(class)==2){

row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2])
names(row_ha)<-classname 
}else if(length(class)==3){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3])
names(row_ha)<-classname
#print(names(row_ha))
}else if(length(class)==4){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3],X4=class_data[,4])
names(row_ha)<-classname
}else if(length(class)>4){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3],X4=class_data[,4],X5=class_data[,5])
names(row_ha)<-classname
}



cn2<-length(quant)
pheno_data<-matrix(NA,dn,cn2)
pheno_col<-list()
for(i in 1:cn2){
ind<-is.element(clname,quant[i])
j<-which(ind==T)
pheno_data[,i]<-DE_res[,j]
if(min(pheno_data[,i])<0 && max(pheno_data[,i])>0){

pheno_col[[i]]<-colorRamp2(c(min(pheno_data[,i]), 0, max(pheno_data[,i])), colset2[[i]])

}else if(min(pheno_data[,i])>0){

pheno_col[[i]]<-colorRamp2(c(0,  max(pheno_data[,i])), colset3[[i]])

}else if(max(pheno_data[,i])<0){

pheno_col[[i]]<-colorRamp2(c(min(pheno_data[,i]),0), colset3[[i]])
}
}


ht_list = Heatmap(res2, 
          name = "expression", 
          col = expr_col_fun, 
         show_row_names  = rowLab, 
          row_names_rot=0,
         column_names_rot=clangles,
         column_names_gp = grid::gpar(fontsize = 15),
         column_names_centered = TRUE,
         top_annotation =  ann_col, 
         left_annotation = row_ha,
         column_title = "Expression")
if(cn2==1){

    ht_list3= Heatmap(pheno_data[,1], name = quant[[1]], col = pheno_col[[1]],show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[1]])

}else{

    for(i in 1:c(cn2-1)){
      ht_list3= Heatmap(pheno_data[,i], name = quant[[i]], col = pheno_col[[i]],show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[i]])+ 
       Heatmap(pheno_data[,cn2], name = quant[cn], col = pheno_col[[cn2]], show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[cn2]]) 
    } 

}

ht_list<-ht_list+ht_list3

    }

}

draw(ht_list, row_km = 2,
    column_title =  paste("differential expression of",dn, "genes between",comp1[1],"and",comp1[2]), 
    column_title_gp = gpar(fontsize = 12, fontface = "bold"), 
   heatmap_legend_side = "left")


dev.off()




}else{
 cat("no method for creating heatmap") 
}

}else{
print("no gene selected for heatmap")
}
}


############################################################
#    atac-seq or ChIP-seq data
############################################################
if(length(dim(atacseq))!=0){
Nci<-nci[2]
r1<-sample1[2]
r2<-sample2[2]
r<-r1+r2
ann_row<-annotation_row[[2]]
ann_col<-annotation_col[[2]]
Colclass<-colclass[[2]]
Rowclass<-rowclass[[2]]
Levels<-tolower(levels[2])

data1<-apply(atacseq[,-c(1:Nci)],2,as.numeric, na.rm=TRUE)
data2<-cbind(as.data.frame(atacseq[,c(1:Nci)]),data1)
if(Normal[2]=="deseq2"){
data2<-DESeq2_datanormalized(countdata=data2,nci=Nci,r1=r1,r2=r2,group=comp2)
normal<-"yes"
}
ind<-is.element(Levels,c("atac-seq","atacseq","chip-seq","chipseq"))
indatcg<-is.element(Levels,c("atac.gene","atac_gene"))
if(ind==TRUE){
Level<-"isoform"
}else if(indatcg==TRUE){
Level<-"atac.gene"
}else{
Level<-"chip.gene"
}

res<-mbetattest(X=data2, 
                nci=Nci, 
                na=r1, 
                nb=r2, 
                alpha=0.5, 
                norm=normal, 
                side=sides, 
                level=Level,
                padjust_methods="TX",
                C=1.222
                )

ncol1<-ncol(res)
res1<-res[,-c((ncol1-5):ncol1)]
ncol2<-ncol(res1)
res2<-res1[,c((ncol2-c(r1+r2)):ncol2)]
ncol3<-ncol(res2)
mean1<-apply(res2[,c(1:r1)],1, mean)
mean2<-apply(res2[,c(c(r1+1):ncol3)],1, mean)

Lg2FC<-log2((mean1+0.05)/(mean2+0.05))
res$log2FC<-Lg2FC


filename2<-filename[[2]]
fname21=paste(filename2,comp2[1],comp2[2],Levels,"NBBttest_result.csv",sep="_")
write.csv(res,file=paste(path,fname21,sep="/"))

fname22=paste(filename2,comp2[1],comp2[2],Levels, "QC_heatmap.pdf",sep="_")

pdf(file = paste(path,fname22,sep="/"), width = 15, height = 15)
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(2,2,5,5))
par(oma=c(7,1,1,13))
QC(dat=data2, nci=Nci, method = "heatmap", colBarColor=Colclass,log = "log")

dev.off()

fname23=paste(filename2,comp2[1],comp2[2],Levels, "QC_twoway_scatterplot.pdf",sep="_")
pdf(file = paste(path,fname23,sep="/"), width = 25, height = 25)
 
p<-QC(dat=data2, nci=Nci, method = "pair", log = "log")
print(p)
dev.off()


fname24=paste(filename2,comp2[1],comp2[2],Levels, "PCA_plot.pdf",sep="_")

pdf(file = paste(path,fname24,sep="/"), width = 15, height = 15)
 
g_level=rep(comp2,c(r1,r2))
pp<-QC(dat=data2, nci=Nci, method = "PCA", g_level=g_level)
print(pp)

dev.off()


r<-r1+r2
n<-ncol(res)
m<-Nci+r+6
if(n>m){
Nci<-Nci+1
}

sample_a1<-colnames(data2)[Nci+1] #name of the first sample in conidition 1
sample_an<-colnames(data2)[Nci+r1] #name of the end sample in condition 1
sample_b1<-colnames(data2)[Nci+r1+1] #name of the first sample in condition 2
sample_bn<-colnames(data2)[Nci+r1+r2] # name of the last sample in condition 2

sample_length<-mean(nchar(sample_a1),nchar(sample_an),nchar(sample_b1),
                    nchar(sample_bn)) # average length of r sample names
if(r<=10){
  if(sample_length<=10){
  clangles<-0
  cangles<-"0"
  }else if(sample_length>10&&sample_length<=20){
    clangles<-90 
    cangles<-"90"
  }else{
    clangles<-45 
    cangles<-"45"
  }
}else{
  if (sample_length<=10){
    clangles<-90
    cangles<-"90"
  }else{
    clangles<-45
    cangles<-"45"
  }
}

clname<-tolower(colnames(res))
if(Level!="isoform"){
ind1<-is.element(clname,c("gene_id","geneid","gene.id"))
IDcola<-which(ind1==TRUE)
clname[ind1]<-"Gene_ID"
ind2<-is.element(clname,c("gene","gene_symbol","gene.symbol","symbol","gene.name","gene_name"))
IDcola<-which(ind2==TRUE)
clname[ind2]<-"Gene"
IDcolb<-which(ind2==TRUE)

colnames(res)<-clname
Gene<-res$Gene
gene<-unique(Gene)

if(length(Gene)==length(gene)){
row.names(res)<-Gene
if(length(dim(ann_row))!=0){
row.names(ann_row)<-Gene
}
IDcol=IDcolb
}else{
row.names(res)<-res$Gene_ID
if(length(dim(ann_row))!=0){
row.names(ann_row)<-res$Gene_ID
}
IDcol=IDcola
}
}else{

ind1<-is.element(clname,c("peakid","peak_id","interval","interval_id","gene_id","geneid"))
IDcol<-which(ind1==TRUE)
clname[ind1]<-"PeakID"
}

colnames(res)<-clname

row.names(res)<-res$PeakID

if(Level!="isoform"){
Nci<-1
}

DE_res<-subset(res,res$padj<0.05)


dn<-nrow(DE_res)
#hth<-Height(dn)

if(dn>10){

rowlab<-ifelse(dn>10&&dn<=100, "yes", "no")
Rowlab<-ifelse(dn>10&&dn<=100, T, F)
rowLab<-ifelse(dn>10&&dn<=100, TRUE, FALSE)

if(heatmap[2]=="myheatmap"){

m<-nrow(res)

if(length(Rowclass)!=0){

clname<-tolower(colnames(res))
Rowclass<-tolower(Rowclass)

ind<-is.element(clname,Rowclass)
j<-which(ind==T)
class_row<-res[,j]



k<-length(levels(factor(class_row)))
factors<-levels(factor(class_row))
cols_branches<-rainbow(k)
classrow<-rep(NA,m)

for(i in 1:m){
   for(j in 1:k){
    if(class_row[i]==factors[j]){
    classrow[i]<-cols_branches[j]
      }
    }
  }

}else{
classrow<-NULL
}

res$selection<-0
res$selection[which(res$padj < 0.05)] = 1


fname24=paste(filename2,comp2[1],comp2[2],Levels, "NBBttest_myheatmap.pdf",sep="_")
pdf(file = paste(path,fname24,sep="/"), width = wth[1], height = hth[1])
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,7.5,7.5,18))
par(oma=c(5,5,6,15))

myheatmap (dat=res, 
           IDcol=IDcol, 
           nci=Nci, 
           r=r, 
           r1=r1,
           r2=r2, 
           colrs=colors, 
           tree=tree,
           method=trmethod,
           rowBarColor=classrow,
           colBarColor=Colclass, 
           labrow=rowlab, 
           labcol="yes", 
           rsort="yes", 
           adjrow=c(0.3, 0.0 ), 
           adjcol = c(0.5, 1.5), 
           rwangle=0, 
           clangle=clangles,
           maptitle=paste("differential expression of ",dn,"DE",Level,"between\n", 
                            comp2[1],"and",comp2[2]))

dev.off()


if(dn>100){

res$classrow<-classrow
res.sort<-res[order(res$padj),]
res.sort100<-res.sort[c(1:100),]
b1<-25
b2<-22
if(Level=="isoform"){
res.sort100[,IDcol]<-paste(res.sort100[,IDcol],res.sort100$gene,sep="_")
b1<-48
b2<-46
}

classrow1<-res.sort100$classrow
res.sort100<-res.sort100[,-nrow(res.sort100)]


fname25=paste(filename2,comp2[1],comp2[2],"NBBttest_top_100DE",Level,"myheatmap.pdf",sep="_")
pdf(file = paste(path,fname25,sep="/"), width = wth[2], height = hth[2])

oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,5.5,3.5,b1))
par(oma=c(5,5,3,b2))
par(cex.main=2.5)

myheatmap(res.sort100, 
           IDcol=IDcol, 
           nci=Nci, 
           r=r, 
           r1=r1,
           r2=r2, 
           colrs=colors, 
           rwcex = 3.5,
           clcex = 5.5,
           tree=tree,
           method=trmethod,
           ky = 1.0,
           rowBarColor=classrow1,
           colBarColor=Colclass, 
           labrow="yes", 
           labcol="yes", 
           rsort="yes", 
           adjrow=c(0.0, 0.0 ), 
           adjcol = c(0.5, 1.5), 
           rwangle=0, 
           clangle=clangles,
           maptitle=paste("differential expression of top 100DE",Level,"between", 
                            comp2[1],"and",comp2[2]))
dev.off()

}



}else if(heatmap[2]=="myheatmap2"){


m<-nrow(res)
if(length(Rowclass)!=0){


clname<-tolower(colnames(res))
Rowclass<-tolower(Rowclass)

ind<-is.element(clname,Rowclass)
j<-which(ind==T)
class_row<-res[,j]


k<-length(levels(factor(class_row)))
factors<-levels(factor(class_row))
cols_branches<-rainbow(k)
classrow<-rep(NA,m)

for(i in 1:m){
   for(j in 1:k){
    if(class_row[i]==factors[j]){
    classrow[i]<-cols_branches[j]
      }
    }
  }

}else{
classrow<-NULL
}


res$selection<-0

res$selection[which(res$padj < 0.05)] = 1

fname26=paste(filename2,comp2[1],comp2[2],Levels, "NBBttest_myheatmap2.pdf",sep="_")
pdf(file = paste(path,fname26,sep="/"), width = wth[1], height = hth[1])
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,7.5,7.5,13.5))
par(oma=c(5,5,3,12))


myheatmap2(dat=res,
             IDcol = IDcol,
             nci = Nci,
             r=r,
             colrs = colors,
             rwcex = 3.0,
             clcex = 3.0,
             x = 10,
             tree = tree,
             method = trmethod,
             ky = 1.5,
             rowBarColor = classrow,
             colBarColor = Colclass,
             labrow = rowlab,
             labcol = "yes",
             rsort = "yes",
             adjrow = c(0.0, 0.0),
             adjcol = c(0.5, 1.5) ,
             rwangle = 0,
             clangle = clangles,
             maptitle = paste("differential expression of", dn,"DE",Level,"between", 
                                comp2[1],"and",comp2[2])
             )

dev.off()


if(dn>100){


res$classrow<-classrow
res.sort<-res[order(res$padj),]
res.sort100<-res.sort[c(1:100),]
b1<-35
b2<-32
if(Level=="isoform"){
res.sort100[,IDcol]<-paste(res.sort100[,IDcol],res.sort100$gene,sep="_")
b1<-48
b2<-46
}

classrow1<-res.sort100$classrow
res.sort100<-res.sort100[,-nrow(res.sort100)]


fname27=paste(filename2,comp2[1],comp2[2],Levels, "NBBttest_top_100DE",Level,"myheatmap2.pdf",sep="_")

pdf(file = paste(path,fname27,sep="/"),width = wth[2], height =hth[2])
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,5.5,1.5,b1))
par(oma=c(5,5,3,b2))



myheatmap2(dat=res.sort100,
             IDcol = IDcol,
             nci = Nci,
             r=r,
             colrs = colors,
             rwcex = 3.0,
             clcex = 3.0,
             x = 10,
             tree = tree,
             method = trmethod,
             ky = 1.5,
             rowBarColor = classrow,
             colBarColor = Colclass,
             labrow = "yes",
             labcol = "yes",
             rsort = "yes",
             adjrow = c(0.0, 0.5),
             adjcol = c(0.5, 1.5) ,
             rwangle = 0,
             clangle = clangles,
             maptitle = paste("differential expression of top 100DE",Level,"between", 
                                comp2[1],"and",comp2[2])
             )

dev.off()


}


}else if(heatmap[2]=="pheatmap"){


DE_res<-subset(res,res$padj<0.05)


#DE_ann_row<-ann_row

res1<-as.matrix(DE_res[,c((1+Nci):(Nci+r))])

row.names(ann_col)<-colnames(res1)
rowlab<-ifelse(dn>10&&dn<=100, T, F)

if(length(ann_row)!=0){

cn<-length(ann_row)

class_data<-matrix(NA,dn,cn)
clname<-colnames(DE_res)
ann_row<-tolower(ann_row)


ind<-is.element(clname,ann_row)
j<-which(ind==T)

class_data<-DE_res[,j]


DE_ann_row<-data.frame(class_data)
colnames(DE_ann_row)<-ann_row
row.names(DE_ann_row)<-row.names(DE_res)

}else{

if(Level!="isoform"){
tv<-DE_res$gtvalue
}else{
tv<-DE_res$tv
}

TV<-rep("-",length(tv))
for(i in 1:length(tv)){
 if(tv[i]>0){
TV[i]<-"+"
}
}

DE_ann_row <-data.frame(class=TV)

row.names(DE_ann_row)<-row.names(DE_res)

}

if(tree=="both"){
cclust=TRUE
rclust=TRUE
}else if(tree=="row"){
cclust=FALSE
rclust=TRUE
}else if(tree=="culumn"){
cclust=TRUE
rclust=FALSE
}

fname28=paste(filename2,comp2[1],comp2[2],Levels, "NBBttest_pheatmap.pdf",sep="_")
pdf(file = paste(path,fname28,sep="/"),width = wth[1], height =hth[1])
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,5.5,3.5,2.3))
par(oma=c(5,5,3,1))

p<-pheatmap(res1, 
         color=colr, 
         scale="row", 
         cluster_rows = rclust,
         cluster_cols=cclust, 
         clustering_distance_rows = trmethod,
         clustering_distance_cols = trmethod,
         angle_col="90", 
         fontsize = 15,
         fontsize_col =25,
         annotation_col = ann_col, 
         annotation_row=DE_ann_row,
         show_rownames =Rowlab,
         cutree_rows = ctrw,
         cutree_cols = ctrc,
         main = paste("differential expression of",dn,"DE", Level,"between",comp2[1],"and",comp2[2]))
    print(p)

dev.off()


if(dn>=100){

res.sort<-res[order(res$padj),]
res.sort100<-res.sort[c(1:100),]

res.sort100a<-res.sort100[,c((1+Nci):(Nci+r))]
b1<-25
b2<-22
if(Level=="isoform"){
row.names(res.sort100a)<-paste(res.sort100[,IDcol],res.sort100$gene,sep="_")
b1<-38
b2<-36
}else{
row.names(res.sort100a)<-res.sort100[,IDcol]
}

fname29=paste(filename2,comp2[1],comp2[2],Levels, "NBBttest_top_100DE",Level,"pheatmap.pdf",sep="_")
pdf(file = paste(path,fname29,sep="/"),height =13)
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,5.5,1.5,b1))
par(oma=c(5,5,3,b2))


p<-pheatmap(res.sort100a, 
         color=colr, 
         scale="row", 
         cluster_rows = rclust,
         cluster_cols=cclust, 
         clustering_distance_rows = trmethod,
         clustering_distance_cols = trmethod,
         angle_col="45", 
         annotation_col = ann_col, 
#         annotation_row=DE_ann_row,
         show_rownames =TRUE,
         fontsize = 5, 
#         fontsize_col =35,
         cutree_rows = ctrw,
         cutree_cols = ctrc,
         main = paste("differential expression of top 100DE", Level,"between", comp2[1],"and",comp2[2])
#          cellwidth=200
         )
    print(p)

dev.off()

}



}else if(heatmap[2]=="complexheatmap"){

res1<-DE_res[,c((1+Nci):(Nci+r))]

row.names(res1)<-DE_res[,IDcol]

scale_rows<-function (x) 
{
    m = apply(x, 1, mean, na.rm = T)
    s = apply(x, 1, sd, na.rm = T)
    return((x - m)/s)
}

res2<-scale_rows(res1)

expr_col_fun = colorRamp2(c(-2, 0, 2), pcolor)

fname30=paste(filename2,comp2[1],comp2[2],Levels, "NBBttest_ComplexHeatmap.pdf",sep="_")

pdf(file = paste(path,fname30,sep="/"), width = wth[1], height = hth[1])

column_tree = hclust(dist(t(res2)))
column_order = column_tree$order


ht_opt(
    legend_title_gp = gpar(fontsize = 20, fontface = "bold"), 
    legend_labels_gp = gpar(fontsize = 20), 
    heatmap_column_names_gp = gpar(fontsize = 20),
    heatmap_column_title_gp = gpar(fontsize = 20),
    heatmap_row_title_gp = gpar(fontsize = 20)
)


if(length(ann_row)==0){


if(Level=="atac.gene"){
tv<-DE_res$gtvalue
}else{
tv<-DE_res$tv
}

TV<-rep("Down",length(tv))
for(i in 1:length(tv)){
 if(tv[i]>0){
TV[i]<-"Up"
}
}

row_ha =  rowAnnotation(class = TV)

#pvalue_col_fun = colorRamp2(c(0, 2, 4), c("white", "white", "red"))
#pvalue=-log10(DE_res$pvalue)

ht_list = Heatmap(res2, 
          name = "expression", 
          col = expr_col_fun, 
         show_row_names  = rowLab, 
          row_names_rot=0,
         column_names_rot=clangles,
         column_names_gp = grid::gpar(fontsize = 15),
         column_names_centered = TRUE,
         top_annotation =  ann_col, 
         left_annotation=row_ha,
         column_title = "")

}else {

colset<-c("Greens","Red","Blue","Orange","Cyan")
colset2<-list(c("blue", "white", "red"), c("green", "white", "red"),c("orange","white","red"),c("cyan","white","red"),c("yellow","white","purple"))
colset3<-list(c("white", "red"), c("white","green"),c("white","orange"),c("white","cyan"),c("white","purple"))

class<-ann_row[[1]][[1]]
classname<-ann_row[[1]][[2]]
quant<-ann_row[[2]]

if(length(class)>0&length(quant)==0){

cn<-length(class)

class_data<-matrix(NA,dn,cn)
clname<-colnames(DE_res)
class<-tolower(class)
ind<-is.element(clname,class)
j<-which(ind==T)

class_data<-DE_res[,j]



colnames(class_data)<-class

cn<-length(class)

class_data<-matrix(NA,dn,cn)
clname<-colnames(DE_res)
for(i in 1:cn){
ind<-is.element(clname,class[[i]])
j<-which(ind==T)
class_data[,i]<-DE_res[,j]
}
colnames(class_data)<-class
if(length(class)==1){
row_ha = rowAnnotation(class = class_data[,1])
}else if(length(class)==2){

row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2])

names(row_ha)<-classname 
}else if(length(class)==3){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3])
names(row_ha)<-classname
}else if(length(class)==4){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3],X4=class_data[,4])
names(row_ha)<-classname
}else if(length(class)>4){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3],X4=class_data[,4],X5=class_data[,5])
names(row_ha)<-classname
}



ht_list = Heatmap(res2, 
          name = "expression", 
          col = expr_col_fun, 
          show_row_names  = rowLab, 
          row_names_rot=0,
          column_names_rot=clangles,
          column_names_gp = grid::gpar(fontsize = 15),
          column_names_centered = TRUE,
          top_annotation =  ann_col,         
          left_annotation=row_ha,
          column_title = "")

 }else if(length(class)==0&length(quant)>0){


cn2<-length(quant)
quant<-tolower(quant)
pheno_data<-matrix(NA,dn,cn2)
pheno_col<-list()
for(i in 1:cn2){
ind<-is.element(clname,quant[i])
j<-which(ind==T)
pheno_data[,i]<-DE_res[,j]

if(min(pheno_data[,i])<0 && max(pheno_data[,i])>0){

pheno_col[[i]]<-colorRamp2(c(min(pheno_data[,i]), 0, max(pheno_data[,i])), colset2[[i]])

}else if(min(pheno_data[,i])>0){

pheno_col[[i]]<-colorRamp2(c(0,  max(pheno_data[,i])), colset3[[i]])

}else if(max(pheno_data[,i])<0){

pheno_col[[i]]<-colorRamp2(c(min(pheno_data[,i]),0), colset3[[i]])
}
}


ht_list = Heatmap(res2, 
          name = "expression", 
          col = expr_col_fun, 
         show_row_names  = rowLab, 
          row_names_rot=0,
         column_names_rot=90,
         column_names_gp = grid::gpar(fontsize = 15),
         column_names_centered = TRUE,
         top_annotation =  ann_col, 
         column_title = "")
if(cn2==1){
 ht_list2= Heatmap(pheno_data[,i], name = quant[[1]], col = pheno_col[[1]],show_column_names=TRUE,
        cluster_columns = FALSE, column_title = "")

}else{
for(i in 1:c(cn2-1)){
 ht_list2= Heatmap(pheno_data[,i], name = quant[[i]], col = pheno_col[[i]],show_column_names=TRUE,
        cluster_columns = FALSE, column_title = "")+ 
       Heatmap(pheno_data[,cn2], name = quant[cn2], col = pheno_col[[cn2]], show_column_names=TRUE,
        cluster_columns = FALSE, column_title = "") 
    } 
}
 ht_list<-ht_list+ht_list2

     }else{

cn<-length(class)
class_data<-matrix(NA,dn,cn)
clname<-colnames(DE_res)
clname<-tolower(clname)

class<-tolower(class)

ind<-is.element(clname,class)
j<-which(ind==T)
class_data<-DE_res[,j]

colnames(class_data)<-class
if(length(class)==1){
row_ha = rowAnnotation(class = class_data[,1])
}else if(length(class)==2){

row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2])
names(row_ha)<-classname 
}else if(length(class)==3){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3])
names(row_ha)<-classname
#print(names(row_ha))
}else if(length(class)==4){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3],X4=class_data[,4])
names(row_ha)<-classname
}else if(length(class)>4){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3],X4=class_data[,4],X5=class_data[,5])
names(row_ha)<-classname
}



cn2<-length(quant)
quant<-tolower(quant)
pheno_data<-matrix(NA,dn,cn2)
pheno_col<-list()
for(i in 1:cn2){
ind<-is.element(clname,quant[i])
j<-which(ind==T)
pheno_data[,i]<-DE_res[,j]
if(min(pheno_data[,i])<0 && max(pheno_data[,i])>0){

pheno_col[[i]]<-colorRamp2(c(min(pheno_data[,i]), 0, max(pheno_data[,i])), colset2[[i]])

}else if(min(pheno_data[,i])>0){

pheno_col[[i]]<-colorRamp2(c(0,  max(pheno_data[,i])), colset3[[i]])

}else if(max(pheno_data[,i])<0){

pheno_col[[i]]<-colorRamp2(c(min(pheno_data[,i]),0), colset3[[i]])
}
}


ht_list = Heatmap(res2, 
          name = "expression", 
          col = expr_col_fun, 
         show_row_names  = rowLab, 
          row_names_rot=0,
         column_names_rot=90,
         column_names_gp = grid::gpar(fontsize = 10),
         column_names_centered = TRUE,
         top_annotation =  ann_col, 
         left_annotation = row_ha,
         column_title = "")
if(cn2==1){
#    ht_list2= Heatmap(class_data[,1], name = class[1], col = class_col[[1]],show_column_names=FALSE,
#        cluster_columns = FALSE, column_title = class[1])
    ht_list3= Heatmap(pheno_data[,1], name = quant[[1]], col = pheno_col[[1]],show_column_names=TRUE,
        cluster_columns = FALSE, column_title = "")

}else{

#   for(i in 1:c(cn-1)){
#     ht_list2= Heatmap(class_data[,i], name = class[i], col = class_col[[i]],show_column_names=FALSE,
#        cluster_columns = FALSE, column_title = class[i])+ 
#       Heatmap(class_data[,cn], name = class[cn], col = class_col[[cn]], show_column_names=FALSE,
#        cluster_columns = FALSE, column_title = class[cn])        
#    }

    for(i in 1:c(cn2-1)){
      ht_list3= Heatmap(pheno_data[,i], name = quant[[i]], col = pheno_col[[i]],show_column_names=TRUE,
        cluster_columns = FALSE, column_title = quant[[i]])+ 
       Heatmap(pheno_data[,cn2], name = quant[cn], col = pheno_col[[cn2]], show_column_names=TRUE,
        cluster_columns = FALSE, column_title = "") 
    } 

}

ht_list<-ht_list+ht_list3

    }

}

draw(ht_list, row_km = 2,
    column_title =  paste("differential expression of",dn, "genes between",comp2[1],"and",comp2[2]), 
    column_title_gp = gpar(fontsize = 10, fontface = "bold"), 
   heatmap_legend_side = "left")


dev.off()


}else{
 cat("no method for creating heatmap") 
}

}else{
print("no gene selected for heatmap")
}
}


######################################################################################################
#      RNA-seq2 data
# RNA-seq2 count data are derived from mapping RNA-seq reads to reference genome 
# at subgene level, including transcriptome being due to RNA splicing in introne, exon, 
# 3'UTR or 5'UTR and exome consisting of multiple RNA exones. RNA-seq2 data have gene_id, 
# transcript_id, isoform_id or exon_id. Such count data were generated by star_stringtie, spladder, rMATS
# HTseq, cufflinks, and HISAT2 from RNA-seq fastq data. 
#######################################################################################################

if(length(dim(RNAseq2))!=0){
Nci<-nci[3]
r1<-sample1[3]
r2<-sample2[3]
r<-r1+r2
ann_row<-annotation_row[[3]]
ann_col<-annotation_col[[3]]
Colclass<-colclass[[3]]
Rowclass<-rowclass[[3]]
Levels<-tolower(levels[3])

data1<-apply(RNAseq2[,-c(1:Nci)],2,as.numeric, na.rm=TRUE)
data2<-cbind(as.data.frame(RNAseq2[,c(1:Nci)]),data1)
if(Normal[3]=="deseq2"){
data2<-DESeq2_datanormalized(countdata=data2,nci=Nci,r1=r1,r2=r2,group=comp3)
normal<-"yes"
}

ind<-is.element(Levels,c("tag","isoform","polya","exon", "transcript", "tracking_id"))
indg<-is.element(Levels,c("polya.gene", "gene"))
if(ind==TRUE){
Level="isoform"
}else if(indg==TRUE){
Level=Levels
}

res<-mbetattest(X=data2, 
                nci=Nci, 
                na=r1, 
                nb=r2, 
                alpha=0.5, 
                norm="yes", 
                side=sides, 
                level=Level,
                padjust_methods=padjust_methods,
                C=1.222
                 )

ncol1<-ncol(res)
res1<-res[,-c((ncol1-5):ncol1)]
ncol2<-ncol(res1)
res2<-res1[,c((ncol2-c(r1+r2)):ncol2)]
ncol3<-ncol(res2)
mean1<-apply(res2[,c(1:r1)],1, mean)
mean2<-apply(res2[,c(c(r1+1):ncol3)],1, mean)

Lg2FC<-log2((mean1+0.05)/(mean2+0.05))
res$log2FC<-Lg2FC

filename3<-filename[[3]]
fname31=paste(filename3,comp3[1],comp3[2],Levels,"NBBttest_result.csv",sep="_")
write.csv(res,file=paste(path,fname31,sep="/"))

fnam32e=paste(filename3,comp3[1],comp3[2],Levels,"QC_heatmap.pdf",sep="_")

pdf(file = paste(path,fnam32e,sep="/"), width = 15, height = 10)
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7,4,7,15))
par(oma=c(6,3,6,14))
QC(dat=data2, nci=Nci, method = "heatmap",  colBarColor=Colclass,log = "log")

dev.off()

fname33=paste(filename3,comp3[1],comp3[2],Levels,"QC_twoway_scatterplot.pdf",sep="_")
pdf(file = paste(path,fname33,sep="/"), width = 25, height = 25)
 
p<-QC(dat=data2, nci=Nci, method = "pair", log = "log")
print(p)
dev.off()


fname34=paste(filename3,comp3[1],comp3[2],"PCAplot.pdf",sep="_")

pdf(file = paste(path,fname34,sep="/"), width = 15, height = 15)
 
g_level=rep(comp3,c(r1,r2))
pp<-QC(dat=data2, nci=Nci, method = "PCA", g_level=g_level)
print(pp)

dev.off()



r<-r1+r2
n<-ncol(res)
m<-Nci+r+6
if(n>m){
Nci<-Nci+1
}

sample_a1<-colnames(data2)[Nci+1] #name of the first sample in conidition 1
sample_an<-colnames(data2)[Nci+r1] #name of the end sample in condition 1
sample_b1<-colnames(data2)[Nci+r1+1] #name of the first sample in condition 2
sample_bn<-colnames(data2)[Nci+r1+r2] # name of the last sample in condition 2

sample_length<-mean(nchar(sample_a1),nchar(sample_an),nchar(sample_b1),
                    nchar(sample_bn)) # average length of r sample names
if(r<=10){
  if(sample_length<=10){
  clangles<-0
  cangles<-"0"
  }else if(sample_length>10&&sample_length<=20){
    clangles<-90 
    cangles<-"90"
  }else{
    clangles<-45 
    cangles<-"45"
  }
}else{
  if (sample_length<=10){
    clangles<-90
    cangles<-"90"
  }else{
    clangles<-45
    cangles<-"45"
  }
}

clname<-tolower(colnames(res))
if(Levels=="polya.gene"||Levels=="gene"||Levels=="splice.gene"){
ind1<-is.element(clname,c("gene_id","geneid"))
IDcola<-which(ind1==TRUE)
clname[ind1]<-"Gene_ID"
ind2<-is.element(clname,c("gene","gene_symbol","gene_name","symbol","gene.name"))
IDcola<-which(ind2==TRUE)
clname[ind2]<-"Gene"
IDcolb<-which(ind2==TRUE)

colnames(res)<-clname
Gene<-res$Gene
gene<-unique(Gene)

if(length(Gene)==length(gene)){
row.names(res)<-Gene
if(length(dim(ann_row))!=0){
row.names(ann_row)<-Gene
}
IDcol=IDcolb
}else{
row.names(res)<-res$Gene_ID
if(length(dim(ann_row))!=0){
row.names(ann_row)<-res$Gene_ID
}
IDcol=IDcola
}
}else if(Level=="isoform"){

ind1<-is.element(clname,c("tagid","tag_id","tag.id"))
ind2<-is.element(clname,c("polya_id","polya.id","polyaid"))
ind3<-is.element(clname,c("exon_id","exon.id","exonid"))
ind4<-is.element(clname,c("transcript_id","transcript.id","transcriptid","t_id"))
ind5<-is.element(clname,c("isoform_id","isoform.id","isformtid","event_id"))
ind6<-is.element(clname,c("tracking_id","tracking.id"))
j1<-which(ind1==TRUE)
j2<-which(ind2==TRUE)
j3<-which(ind3==TRUE)
j4<-which(ind4==TRUE)
j5<-which(ind5==TRUE)
j6<-which(ind5==TRUE)

if(length(j1)>0){
clname[ind1]<-"tag_id"
IDcol<-j1
}else if(length(j2)>0){
clname[ind2]<-"polya_id"
IDcol<-j2
}else if(length(j3)>0){
clname[ind3]<-"exon_id"
IDcol<-j3
}else if(length(j4)>0){
clname[ind4]<-"transcript_id"
IDcol<-j4
}else if(length(j5)>0){
clname[ind5]<-"isoform_id"
IDcol<-j5
}else if(length(j6)>0){
clname[ind6]<-"tracking_id"
IDcol<-j5
}else{
stop("please give tag or exon or polya or transcript or isoform id column in the data")
}
}


colnames(res)<-clname

DE_res<-subset(res,res$padj<fdr)
if(Level!="isoform"){
Nci<-1
}

dn<-nrow(DE_res)

if(dn>10){

rowlab<-ifelse(dn>10&&dn<=100, "yes", "no")
Rowlab<-ifelse(dn>10&&dn<=100, T, F)
rowLab<-ifelse(dn>10&&dn<=100, TRUE, FALSE)


if(heatmap[3]=="myheatmap"){

m<-nrow(res)

if(length(Rowclass)!=0){

clname<-colnames(res)
ind<-is.element(clname,Rowclass)
j<-which(ind==T)
class_row<-res[,j]


k<-length(levels(factor(class_row)))
factors<-levels(factor(class_row))
cols_branches<-rainbow(k)
classrow<-rep(NA,m)

for(i in 1:m){
   for(j in 1:k){
    if(class_row[i]==factors[j]){
    classrow[i]<-cols_branches[j]
      }
    }
  }

}else{
classrow<-NULL
}

res$selection<-0

res$selection[which(res$padj< 0.05)] = 1

fname34=paste(filename3,comp3[1],comp3[2],Levels,"NBBttest_myheatmap.pdf",sep="_")
pdf(file = paste(path,fname34,sep="/"),width = wth[1],height =hth[1])
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,7.5,7.5,3.5))
par(oma=c(5,3,3,2))

myheatmap (dat=res, 
           IDcol=IDcol, 
           nci=Nci, 
           r=r, 
           r1=r1,
           r2=r2,  
           clcex = 5.0,
           tree=tree,
           method=trmethod,
           ky = 1.5,
           rowBarColor=classrow,
           colBarColor=Colclass, 
           labrow=rowlab, 
           labcol="yes", 
           rsort="yes", 
           adjrow=c(0.3, 0.0 ), 
           adjcol = c(0.5, 1.5), 
           rwangle=0, 
           clangle=clangles,
           maptitle=paste("differential expression of ",dn,"DE",Level,"between", 
                            comp3[1],"and",comp3[2])
           )

dev.off()


if(dn>100){

res$classrow<-classrow
res.sort<-res[order(res$padj),]
res.sort100<-res.sort[c(1:100),]
b1<-25
b2<-22
if(Level=="isoform"){
res.sort100[,IDcol]<-paste(res.sort100[,IDcol],res.sort100$gene,sep="_")
b1<-48
b2<-46
}

classrow1<-res.sort100$classrow
fname35=paste(filename3,comp3[1],comp3[2],Levels,"top_100DE",Level,"myheatmap.pdf",sep="_")
pdf(file = paste(path,fname35,sep="/"),width = wth[2],height =hth[2])
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,5.5,3.5,b1))
par(oma=c(5,3,3,b2))


myheatmap(res.sort100, 
           IDcol=IDcol, 
           nci=Nci, 
           r=r, 
           r1=r1,
           r2=r2, 
           colrs=colors, 
           rwcex = 3.0,
           clcex = 3.0,
           tree=tree,
           method=trmethod,
           ky = 1.5,
           rowBarColor=classrow1,
           colBarColor=Colclass, 
           labrow="yes", 
           labcol="yes", 
           rsort="yes", 
           adjrow=c(0.0, 0.50 ), 
           adjcol = c(0.5, 1.5), 
           rwangle=0, 
           clangle=clangles,
           maptitle=paste("differential expression of top 100DE",Level,"between", 
                            comp3[1],"and",comp3[2]))
dev.off()

}



}else if(heatmap[3]=="myheatmap2"){


m<-nrow(res)
if(length(Rowclass)!=0){

clname<-colnames(res)
ind<-is.element(clname,Rowclass)
j<-which(ind==T)
class_row<-res[,j]


k<-length(levels(factor(class_row)))
factors<-levels(factor(class_row))
cols_branches<-rainbow(k)
classrow<-rep(NA,m)

for(i in 1:m){
   for(j in 1:k){
    if(class_row[i]==factors[j]){
    classrow[i]<-cols_branches[j]
      }
    }
  }

}else{
classrow<-NULL
}

res$selection<-0
if(Level!="isoform"){
res$selection[which(res$gpvalue < 0.05)] = 1
}else{
res$selection[which(res$pvalue < 0.05)] = 1
}

fname36=paste(filename3,comp3[1],comp3[2],Levels,"NBBttest_myheatmap2.pdf",sep="_")
pdf(file = paste(path,fname36,sep="/"),width = wth[1],height =hth[1])
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,7.5,7.5,3.5))
par(oma=c(5,3,3,2))


myheatmap2(dat=res,
             IDcol = IDcol,
             nci = Nci,
             r=r,
             colrs = colors,
             rwcex = 2.0,
             clcex = 5.0,
             x = 10,
             tree = tree,
             method = trmethod,
             ky = 1.5,
             rowBarColor = classrow,
             colBarColor = Colclass,
             labrow = rowlab,
             labcol = "yes",
             rsort = "yes",
             adjrow = c(0.2, 0.0),
             adjcol = c(0.5, 1.5) ,
             rwangle = 0,
             clangle = clangles,
             maptitle = paste("differential expression of", dn,"DE",Level,"between", 
                                comp3[1],"and",comp3[2])
             )

dev.off()


if(dn>100){

res$classrow<-classrow
res.sort<-res[order(res$padj),]
res.sort100<-res.sort[c(1:100),]
b1<-25
b2<-22
if(Level=="isoform"){
res.sort100[,IDcol]<-paste(res.sort100[,IDcol],res.sort100$gene,sep="_")
b1<-48
b2<-46
}
classrow1<-res.sort100$classrow

fname37=paste(filename3,comp3[1],comp3[2],Levels,"top_100DE",Level,"myheatmap2.pdf",sep="_")
pdf(file = paste(path,fname37,sep="/"),width = wth[2],height =hth[2])
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,5.5,5.5,b1))
par(oma=c(4,4,4,b2))

myheatmap2(res.sort100, 
           IDcol=IDcol, 
           nci=Nci, 
           r=r, 
           colrs=colors, 
           rwcex = 3.0,
           clcex = 5.0,
           tree=tree,
           method=trmethod, 
           ky = 1.5,
           rowBarColor=classrow1,
           colBarColor=Colclass, 
           labrow="yes", 
           labcol="yes", 
           rsort="yes", 
           adjrow=c(0.0, 0.50 ), 
           adjcol = c(0.5, 1.5), 
           rwangle=0, 
           clangle=clangles,
           maptitle=paste("differential expression of top100DE",Level,"between", 
                            comp3[1],"and",comp3[2]))
dev.off()

}


}else if(heatmap[3]=="pheatmap"){

res1<-as.matrix(DE_res[,c((1+Nci):(Nci+r))])

row.names(ann_col)<-colnames(res1)

rowlab<-ifelse(dn>10&&dn<=100, T, F)

if(length(ann_row)!=0){
cn<-length(ann_row)
class_data<-matrix(NA,dn,cn)
clname<-colnames(DE_res)
for(i in 1:cn){
ind<-is.element(clname,ann_row[i])
j<-which(ind==T)

class_data[,i]<-DE_res[,j]

}

DE_ann_row<-data.frame(class_data)
colnames(DE_ann_row)<-ann_row
row.names(DE_ann_row)<-row.names(DE_res)

}else{

if(Level!="isoform"){
tv<-DE_res$gtvalue
}else{
tv<-DE_res$tv
}

TV<-rep("Down",length(tv))
for(i in 1:length(tv)){
 if(tv[i]>0){
TV[i]<-"Up"
}
}

DE_ann_row <-data.frame(DE_group=TV)
row.names(DE_ann_row)<-row.names(DE_res)


#z<-t(scale(t(res1)))
# cols_branches <- c("red", "blue")
# distance= dist(z, method ="euclidean")    
# hcluster = hclust(distance, method ="ward.D")
# dend1 <- as.dendrogram(hcluster)
# dend1 <- color_branches(dend1, k =2, col = cols_branches)
# col_labels <- get_leaves_branches_col(dend1)  
#DE_ann_row <- col_labels[order(order.dendrogram(dend1))]
#DE_ann_row <-data.frame(group=DE_ann_row)
#row.names(DE_ann_row)<-row.names(res1)
}

if(tree=="both"){
cclust=TRUE
rclust=TRUE
}else if(tree=="row"){
cclust=FALSE
rclust=TRUE
}else if(tree=="culumn"){
cclust=TRUE
rclust=FALSE
}

fname38=paste(filename3,comp3[1],comp3[2],Levels,"NBBttest_pheatmap.pdf",sep="_")
pdf(file = paste(path,fname38,sep="/"),width = wth[1],height =hth[1])
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,5.5,3.5,23))
par(oma=c(7,1,1,1))

p<-pheatmap(res1, 
         color=colr, 
         scale="row", 
         cluster_rows = rclust,
         cluster_cols=cclust, 
         clustering_distance_rows = trmethod,
         clustering_distance_cols = trmethod,
         angle_col=cangles, 
         annotation_col = ann_col, 
         annotation_row=DE_ann_row,
         show_rownames =Rowlab,
         cutree_rows = ctrw,
         cutree_cols = ctrc,
         main = paste("differential expression of",dn,"DE", Level,"between",
                       comp3[1],"and",comp3[2]))
    print(p)

dev.off()


if(dn>=100){

res.sort<-res[order(res$padj),]
res.sort100<-res.sort[c(1:100),]
res.sort100a<-res.sort100[,c((1+Nci):(Nci+r))]
b1<-25
b2<-22
if(Level=="isoform"){
row.names(res.sort100a)<-paste(res.sort100[,IDcol],res.sort100$gene,sep="_")
b1<-38
b2<-36
}

fname39=paste(filename3,comp3[1],comp3[2],Levels,"NBBttest_top_100DE",Level,"pheatmap.pdf",sep="_")
pdf(file = paste(path,fname39,sep="/"), height =20)
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,5.5,1.5,b1))
par(oma=c(5,3,3,b2))


p<-pheatmap(res.sort100a, 
         color=colr, 
         scale="row", 
         cluster_rows = rclust,
         cluster_cols=cclust, 
         clustering_distance_rows = trmethod,
         clustering_distance_cols = trmethod,
         angle_col="45", 
         annotation_col = ann_col, 
#         annotation_row=DE_ann_row,
         show_rownames =TRUE,
         fontsize = 5, 
#         fontsize_col =35,
         cutree_rows = ctrw,
         cutree_cols = ctrc,
         main = paste("differential expression of top 100DE", Level,"between", comp3[1],"and",comp3[2])
#          cellwidth=200
         )
    print(p)

dev.off()

}



}else if(heatmap[3]=="complexheatmap"){

res1<-DE_res[,c((1+Nci):(Nci+r))]

row.names(res1)<-DE_res[,IDcol]

scale_rows<-function (x) 
{
    m = apply(x, 1, mean, na.rm = T)
    s = apply(x, 1, sd, na.rm = T)
    return((x - m)/s)
}

res2<-scale_rows(res1)

expr_col_fun = colorRamp2(c(-2, 0, 2), pcolor)
fname40=paste(filename3,comp3[1],comp3[2],Levels,"NBBttest_ComplexHeatmap.pdf",sep="_")

pdf(file = paste(path,fname40,sep="/"),,width = wth[2],height =hth[2])

column_tree = hclust(dist(t(res2)))
column_order = column_tree$order


ht_opt(
    legend_title_gp = grid::gpar(fontsize = 20, fontface = "bold"), 
    legend_labels_gp = grid::gpar(fontsize = 20), 
    heatmap_column_names_gp = grid::gpar(fontsize = 20),
    heatmap_column_title_gp =grid:: gpar(fontsize = 20),
    heatmap_row_title_gp = grid::gpar(fontsize = 20)
)


if(length(ann_row)==0){


if(Level!="isoform"){
tv<-DE_res$gtvalue
}else{
tv<-DE_res$tv
}

TV<-rep("Down",length(tv))
for(i in 1:length(tv)){
 if(tv[i]>0){
TV[i]<-"Up"
}
}

row_ha =  rowAnnotation(group = TV)

ht_list = Heatmap(res2, 
          name = "expression", 
          col = expr_col_fun, 
         show_row_names  = rowLab, 
          row_names_rot=0,
         column_names_rot=clangles,
         column_names_gp = grid::gpar(fontsize = 15),
         column_names_centered = TRUE,
         top_annotation =  ann_col, 
         left_annotation=row_ha,
         column_title = "Expression",column_km = 2,row_km = 2)

}else {

colset<-c("Greens","Red","Blue","Orange","Cyan")
colset2<-list(c("blue", "white", "red"), c("green", "white", "red"),c("orange","white","red"),c("cyan","white","red"),c("yellow","white","purple"))
colset3<-list(c("white", "red"), c("white","green"),c("white","orange"),c("white","cyan"),c("white","purple"))

class<-ann_row[[1]][[1]]
classname<-ann_row[[1]][[2]]
quant<-ann_row[[2]]


if(length(class)>0&length(quant)==0){

cn<-length(class)
class_data<-matrix(NA,dn,cn)
clname<-colnames(DE_res)
for(i in 1:cn){
ind<-is.element(clname,class[i])
j<-which(ind==T)

class_data[,i]<-as.character(DE_res[,j])

}

colnames(class_data)<-class

cn<-length(class)

class_data<-matrix(NA,dn,cn)
clname<-colnames(DE_res)
for(i in 1:cn){
ind<-is.element(clname,class[[i]])
j<-which(ind==T)
class_data[,i]<-as.character(DE_res[,j])
}
colnames(class_data)<-classname
if(length(class)==1){
row_ha = rowAnnotation(X1 = class_data[,1])
names(row_ha)<-classname
}else if(length(class)==2){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2])
names(row_ha)<-classname 
}else if(length(class)==3){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3])
names(row_ha)<-classname
}else if(length(class)==4){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3],X4=class_data[,4])
names(row_ha)<-classname
}else if(length(class)>4){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3],X4=class_data[,4],X5=class_data[,5])
names(row_ha)<-classname
}



ht_list = Heatmap(res2, 
          name = "expression", 
          col = expr_col_fun, 
         show_row_names  = rowLab, 
          row_names_rot=0,
         column_names_rot=clangles,
         column_names_gp = grid::gpar(fontsize = 15),
         column_names_centered = TRUE,
         top_annotation =  ann_col,         
         left_annotation=row_ha,
         column_title = "Expression",column_km = 2,row_km = 2)

 }else if(length(class)==0&length(quant)>0){


cn2<-length(quant)
pheno_data<-matrix(NA,dn,cn2)
pheno_col<-list()
for(i in 1:cn2){
ind<-is.element(clname,quant[i])
j<-which(ind==T)
pheno_data[,i]<-DE_res[,j]
if(min(pheno_data[,i])<0 && max(pheno_data[,i])>0){

pheno_col[[i]]<-colorRamp2(c(min(pheno_data[,i]), 0, max(pheno_data[,i])), colset2[[i]])

}else if(min(pheno_data[,i])>0){

pheno_col[[i]]<-colorRamp2(c(0,  max(pheno_data[,i])), colset3[[i]])

}else if(max(pheno_data[,i])<0){

pheno_col[[i]]<-colorRamp2(c(min(pheno_data[,i]),0), colset3[[i]])
}
}


ht_list = Heatmap(res2, 
          name = "expression", 
          col = expr_col_fun, 
         show_row_names  = rowLab, 
          row_names_rot=0,
         column_names_rot=clangles,
         column_names_gp = grid::gpar(fontsize = 15),
         column_names_centered = TRUE,
         top_annotation =  ann_col, 
         column_title = "Expression",column_km = 2,row_km = 2)
if(cn2==1){
 ht_list2= Heatmap(pheno_data[,i], name = quant[[1]], col = pheno_col[[1]],show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[1]],column_km = 2)

}else{
for(i in 1:c(cn2-1)){
 ht_list2= Heatmap(pheno_data[,i], name = quant[[i]], col = pheno_col[[i]],show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[i]])+ 
       Heatmap(pheno_data[,cn2], name = quant[cn2], col = pheno_col[[cn2]], show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[cn2]],column_km = 2) 
    } 
}
 ht_list<-ht_list+ht_list2

     }else{

cn<-length(class)

class_data<-matrix(NA,dn,cn)
clname<-colnames(DE_res)
for(i in 1:cn){
ind<-is.element(clname,class[[i]])
j<-which(ind==T)
class_data[,i]<-DE_res[,j]
}
colnames(class_data)<-classname
if(length(class)==1){
row_ha = rowAnnotation(class = class_data[,1])
}else if(length(class)==2){

row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2])
names(row_ha)<-classname 
}else if(length(class)==3){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3])
names(row_ha)<-classname
#print(names(row_ha))
}else if(length(class)==4){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3],X4=class_data[,4])
names(row_ha)<-classname
}else if(length(class)>4){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3],X4=class_data[,4],X5=class_data[,5])
names(row_ha)<-classname
}



cn2<-length(quant)
pheno_data<-matrix(NA,dn,cn2)
pheno_col<-list()
for(i in 1:cn2){
ind<-is.element(clname,quant[i])
j<-which(ind==T)
pheno_data[,i]<-DE_res[,j]
if(min(pheno_data[,i])<0 && max(pheno_data[,i])>0){

pheno_col[[i]]<-colorRamp2(c(min(pheno_data[,i]), 0, max(pheno_data[,i])), colset2[[i]])

}else if(min(pheno_data[,i])>0){

pheno_col[[i]]<-colorRamp2(c(0,  max(pheno_data[,i])), colset3[[i]])

}else if(max(pheno_data[,i])<0){

pheno_col[[i]]<-colorRamp2(c(min(pheno_data[,i]),0), colset3[[i]])
}
}


ht_list = Heatmap(res2, 
          name = "expression", 
          col = expr_col_fun, 
          show_row_names  = rowLab, 
          row_names_rot=0,
         column_names_rot=clangles,
         column_names_gp = grid::gpar(fontsize = 15),
         column_names_centered = TRUE,
         top_annotation =  ann_col, 
         left_annotation = row_ha,
         column_title = "Expression",column_km = 2,row_km = 2)
if(cn2==1){
        ht_list3= Heatmap(pheno_data[,1], name = quant[[1]], col = pheno_col[[1]],show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[1]],column_km = 2,row_km = 2)

}else{

    for(i in 1:c(cn2-1)){
      ht_list3= Heatmap(pheno_data[,i], name = quant[[i]], col = pheno_col[[i]],show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[i]])+ 
       Heatmap(pheno_data[,cn2], name = quant[cn], col = pheno_col[[cn2]], show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[cn2]],column_km = 2,row_km = 2) 
    } 

}

ht_list<-ht_list+ht_list3

    }

}

draw(ht_list, row_km = 2,
    column_title =  paste("differential expression of",dn, "genes between",comp3[1],"and",comp3[2]), 
    column_title_gp = grid::gpar(fontsize = 10, fontface = "bold"), 
   heatmap_legend_side = "left")


dev.off()


}else{
 cat("no method for creating heatmap") 
}

}else{
print("no gene selected for heatmap")
}
}


############################################################
#   CRISPR-seq data or GRNA-seq
############################################################


if(length(dim(CRISPRseq))!=0){
Nci<-nci[4]
r1<-sample1[4]
r2<-sample2[4]
r<-r1+r2
ann_row<-annotation_row[[4]]
ann_col<-annotation_col[[4]]
Colclass<-colclass[[4]]
Rowclass<-rowclass[[4]]
Levels<-tolower(levels[4])

data1<-apply(CRISPRseq[,-c(1:Nci)],2,as.numeric, na.rm=TRUE)
data2<-cbind(as.data.frame(CRISPRseq[,c(1:Nci)]),data1)

if(Normal[4]=="deseq2"){
data2<-DESeq2_datanormalized(countdata=data2,nci=Nci,r1=r1,r2=r2,group=comp4)
normal<-"yes"
}

ind<-is.element(Levels,c("sgrna","tag_id","tag.id","crispr","srna"))

if(ind==TRUE){
Level<-"sgRNA"
}else{
Level<-"crispr.gene"
}


res<-mbetattest(X=data2, 
                nci=Nci, 
                na=r1, 
                nb=r2, 
                alpha=0.5, 
                norm="yes", 
                side=sides, 
                level=Level,
                padjust_methods="TX",
                C=1.222
                 )



ncol1<-ncol(res)
res1<-res[,-c((ncol1-5):ncol1)]
ncol2<-ncol(res1)
res2<-res1[,c((ncol2-c(r1+r2)):ncol2)]
ncol3<-ncol(res2)
mean1<-apply(res2[,c(1:r1)],1, mean)
mean2<-apply(res2[,c(c(r1+1):ncol3)],1, mean)

Lg2FC<-log2((mean1+0.05)/(mean2+0.05))
res$log2FC<-Lg2FC


filename4<-filename[[4]]
fname41=paste(filename4,comp4[1],comp4[2],Level, "NBBttest_result.csv",sep="_")
write.csv(res,file=paste(path,fname41,sep="/"))

fname42=paste(filename4,comp4[1],comp4[2],Level,"QC_heatmap.pdf",sep="_")

pdf(file = paste(path,fname42,sep="/"), width = 15, height = 10)
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7,4,7,15))
par(oma=c(6,3,6,14))
QC(dat=data2, nci=Nci, method = "heatmap",  colBarColor=Colclass,log = "log")

dev.off()

fname43=paste(filename4,comp4[1],comp4[2],Level,"QC_twoway_scatterplot.pdf",sep="_")
pdf(file = paste(path,fname43,sep="/"), width = 25, height = 25)
 
p<-QC(dat=data2, nci=Nci, method = "pair", log = "log")
print(p)
dev.off()


fname44=paste(filename4,comp4[1],comp4[2],"PCAplot.pdf",sep="_")

pdf(file = paste(path,fname44,sep="/"), width = 15, height = 15)
 
g_level=rep(comp4,c(r1,r2))
pp<-QC(dat=data2, nci=Nci, method = "PCA", g_level=g_level)
print(pp)

dev.off()






r<-r1+r2
n<-ncol(res)
m<-Nci+r+6
if(n>m){
Nci<-Nci+1
}



sample_a1<-colnames(data2)[Nci+1] #name of the first sample in conidition 1
sample_an<-colnames(data2)[Nci+r1] #name of the end sample in condition 1
sample_b1<-colnames(data2)[Nci+r1+1] #name of the first sample in condition 2
sample_bn<-colnames(data2)[Nci+r1+r2] # name of the last sample in condition 2

sample_length<-mean(nchar(sample_a1),nchar(sample_an),nchar(sample_b1),
                    nchar(sample_bn)) # average length of r sample names
if(r<=10){
  if(sample_length<=10){
  clangles<-0
  cangles<-"0"
  }else if(sample_length>10&&sample_length<=20){
    clangles<-90 
    cangles<-"90"
  }else{
    clangles<-45 
    cangles<-"45"
  }
}else{
  if (sample_length<=10){
    clangles<-90
    cangles<-"90"
  }else{
    clangles<-45
    cangles<-"45"
  }
}

clname<-tolower(colnames(res))
if(Level!="sgRNA"){
ind1<-is.element(clname,c("gene_id","geneid","gene.id"))
IDcola<-which(ind1==TRUE)
clname[ind1]<-"Gene_ID"
ind2<-is.element(clname,c("gene","gene_symbol","symbol","gene.name"))
IDcola<-which(ind2==TRUE)
clname[ind2]<-"Gene"
IDcolb<-which(ind2==TRUE)

colnames(res)<-clname
Gene<-res$Gene
gene<-unique(Gene)

if(length(Gene)==length(gene)){
row.names(res)<-Gene
if(length(dim(ann_row))!=0){
row.names(ann_row)<-Gene
}
IDcol=IDcolb
}else{
row.names(res)<-res$Gene_ID
if(length(dim(ann_row))!=0){
row.names(ann_row)<-res$Gene_ID
}
IDcol=IDcola
}
}else{

ind1<-is.element(clname,c("sgrna","gene_id","tagid","tag_id","tag.id","id"))
IDcol<-which(ind1==TRUE)
clname[ind1]<-"sgRNA"

}

colnames(res)<-clname

DE_res<-subset(res,res$padj<fdr)

dn<-nrow(DE_res)


if(dn>10){

rowlab<-ifelse(dn>10&&dn<=100, "yes", "no")
Rowlab<-ifelse(dn>10&&dn<=100, T, F)
rowLab<-ifelse(dn>10&&dn<=100, TRUE, FALSE)


if(dn>100){
res.sort<-res[order(res$padj),]
res.sort100<-res.sort[c(1:100),]
}



if(heatmap[4]=="myheatmap"){

m<-nrow(res)

if(length(Rowclass)!=0){

clname<-colnames(res)
ind<-is.element(clname,Rowclass)
j<-which(ind==T)
class_row<-res[,j]


k<-length(levels(factor(class_row)))
factors<-levels(factor(class_row))
cols_branches<-rainbow(k)
classrow<-rep(NA,m)

for(i in 1:m){
   for(j in 1:k){
    if(class_row[i]==factors[j]){
    classrow[i]<-cols_branches[j]
      }
    }
  }

}else{
classrow<-NULL
}

res$selection<-0

res$selection[which(res$padj < 0.05)] = 1
if(Level=="crispr.gene"){
Nci=Nci-1
}

fname44=paste(filename4,comp4[1],comp4[2],Level,"NBBttest_myheatmap.pdf",sep="_")
pdf(file = paste(path,fname44,sep="/"),width = wth[1],height =hth[1])
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,5.5,3.5,20))
par(oma=c(4,3,3,18))

myheatmap (dat=res, 
           IDcol=IDcol, 
           nci=Nci, 
           r=r, 
           r1=r1,
           r2=r2, 
           rwcex = 3.0,
           clcex = 5.0,          
           colrs=colors, 
           tree=tree,
           method=trmethod,
           ky = 1.0,
           rowBarColor=classrow,
           colBarColor=Colclass, 
           labrow=rowlab, 
           labcol="yes", 
           rsort="yes", 
           adjrow=c(0.0, 0.50 ), 
           adjcol = c(0.5, 1.5), 
           rwangle=0, 
           clangle=clangles,
           maptitle=paste("differential expression of ",dn,"DE",Level,"between", 
                            comp4[1],"and",comp4[2]))

dev.off()


if(dn>100){

res$classrow<-classrow
res.sort<-res[order(res$padj),]
res.sort100<-res.sort[c(1:100),]

classrow1<-res.sort100$classrow
fname45=paste(filename4,comp4[1],comp4[2],Level,"top_100DE",Level,"myheatmap.pdf",sep="_")
pdf(file = paste(path,fname45,sep="/"),width = wth[2],height =hth[2])

oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,5.5,5.5,35))
par(oma=c(5,4,4,33))

myheatmap(res.sort100, 
           IDcol=IDcol, 
           nci=Nci, 
           r=r, 
           r1=r1,
           r2=r2, 
           colrs=colors, 
           rwcex = 3.0,
           clcex = 5.0,
           tree=tree,
           method=trmethod,
           ky = 1.5,
           rowBarColor=classrow1,
           colBarColor=Colclass, 
           labrow="yes", 
           labcol="yes", 
           rsort="yes", 
           adjrow=c(0.0, 0.5 ), 
           adjcol = c(0.5, 1.5), 
           rwangle=0, 
           clangle=clangles,
           maptitle=paste("differential expression of top100DE",Level,"between", 
                            comp4[1],"and",comp4[2]))
dev.off()

}


}else if(heatmap[4]=="myheatmap2"){


m<-nrow(res)
if(length(Rowclass)!=0){

clname<-colnames(res)
ind<-is.element(clname,Rowclass)
j<-which(ind==T)
class_row<-res[,j]


k<-length(levels(factor(class_row)))
factors<-levels(factor(class_row))
cols_branches<-rainbow(k)
classrow<-rep(NA,m)

for(i in 1:m){
   for(j in 1:k){
    if(class_row[i]==factors[j]){
    classrow[i]<-cols_branches[j]
      }
    }
  }

}else{
classrow<-NULL
}

res$selection<-0

res$selection[which(res$padj < 0.05)] = 1

if(Level!="sgRNA"){
Nci=Nci-1
}


fname46=paste(filename4,comp4[1],comp4[2],Level,"NBBttest_myheatmap2.pdf",sep="_")
pdf(file = paste(path,fname46,sep="/"), width = wth[1], height = hth[1])
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,5.5,5.5,23))
par(oma=c(4,4,3,22))

myheatmap2(dat=res,
             IDcol = IDcol,
             nci = Nci,
             r=r,
             colrs = colors,
             rwcex = 5.0,
             clcex = 5.0,
             x = 10,
             tree = tree,
             method = trmethod,
             ky = 1.5,
             rowBarColor = classrow,
             colBarColor = Colclass,
             labrow = rowlab,
             labcol = "yes",
             rsort = "yes",
             adjrow = c(0.0, 0.50),
             adjcol = c(0.5, 1.5) ,
             rwangle = 0,
             clangle = clangles,
             maptitle = paste("differential expression of", dn,"DE",Level,"between", 
                                comp4[1],"and",comp4[2])
             )

dev.off()

if(dn>100){

res$classrow<-classrow
res.sort<-res[order(res$padj),]
res.sort100<-res.sort[c(1:100),]

classrow1<-res.sort100$classrow
fname47=paste(filename4,comp4[1],comp4[2],"top_100DE",Level,"myheatmap2.pdf",sep="_")
pdf(file = paste(path,fname47,sep="/"),width = wth[2],height =hth[2])
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,5.5,5.5,35))
par(oma=c(5,4,4,33))

myheatmap2(res.sort100, 
           IDcol=IDcol, 
           nci=Nci, 
           r=r, 
           colrs=colors, 
           rwcex = 3.0,
           clcex = 5.0,
           tree=tree,
           method=trmethod,
           rowBarColor=classrow1,
           colBarColor=Colclass, 
           labrow="yes", 
           labcol="yes", 
           rsort="yes", 
           adjrow=c(0.0, 0.5 ), 
           adjcol = c(0.5, 1.5), 
           rwangle=0, 
           clangle=clangles,
           maptitle=paste("differential expression of top 100DE",Level,"between", 
                            comp4[1],"and",comp4[2]))
dev.off()

}

}else if(heatmap[4]=="pheatmap"){

if(Level=="crispr.gene"){
Nci=Nci-1
}

res1<-as.matrix(DE_res[,c((1+Nci):(Nci+r))])

row.names(ann_col)<-colnames(res1)
rowlab<-ifelse(dn>10&&dn<=100, T, F)

if(length(ann_row)!=0){
cn<-length(ann_row)
class_data<-matrix(NA,dn,cn)
clname<-colnames(DE_res)
for(i in 1:cn){

ind<-is.element(clname,ann_row[i])
j<-which(ind==T)

class_data[,i]<-DE_res[,j]

}

DE_ann_row<-data.frame(class_data)
colnames(DE_ann_row)<-ann_row
row.names(DE_ann_row)<-row.names(DE_res)

}else{

if(Level=="crispr.gene"){
tv<-DE_res$gtvalue
}else{
tv<-DE_res$tv
}

TV<-rep("Down",length(tv))
for(i in 1:length(tv)){
 if(tv[i]>0){
TV[i]<-"Up"
}
}

DE_ann_row <-data.frame(group=TV)
row.names(DE_ann_row)<-row.names(DE_res)


#z<-t(scale(t(res1)))
# cols_branches <- c("red", "blue")
# distance= dist(z, method ="euclidean")    
# hcluster = hclust(distance, method ="ward.D")
# dend1 <- as.dendrogram(hcluster)
# dend1 <- color_branches(dend1, k =2, col = cols_branches)
# col_labels <- get_leaves_branches_col(dend1)  
#DE_ann_row <- col_labels[order(order.dendrogram(dend1))]
#DE_ann_row <-data.frame(group=DE_ann_row)
#row.names(DE_ann_row)<-row.names(res1)
}

if(tree=="both"){
cclust=TRUE
rclust=TRUE
}else if(tree=="row"){
cclust=FALSE
rclust=TRUE
}else if(tree=="culumn"){
cclust=TRUE
rclust=FALSE
}

fname48=paste(filename4,comp4[1],comp4[2],Level,"NBBttest_pheatmap.pdf",sep="_")
pdf(file = paste(path,fname48,sep="/"),width = 25,height =20)
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,6.5,5.5,28))
par(oma=c(6,5,5,24))

p<-pheatmap(res1, 
         color=colr, 
         scale="row", 
         cluster_rows = rclust,
         cluster_cols=cclust, 
         clustering_distance_rows = trmethod,
         clustering_distance_cols = trmethod,
         angle_col=cangles, 
         annotation_col = ann_col, 
         annotation_row=DE_ann_row,
         show_rownames =Rowlab,
         fontsize = 25,
         fontsize_col =35,
         cutree_rows = ctrw,
         cutree_cols = ctrc,
         main = paste("differential expression of",dn,"DE", Level,"between",comp4[1],"and",comp4[2]),
#         cellwidth=10
          )
    print(p)

dev.off()


if(dn>=100){

res.sort<-res[order(res$padj),]
res.sort100<-res.sort[c(1:100),]
res.sort100a<-res.sort100[,c((1+Nci):(Nci+r))]
if(Level=="sgRNA"){
row.names(res.sort100a)<-res.sort100$sgRNA
}else{
row.names(res.sort100a)<-res.sort100$Gene
}

fname49=paste(filename4,comp4[1],comp4[2],"NBBttest_top_100DE",Level, "pheatmap.pdf",sep="_")
pdf(file = paste(path,fname49,sep="/"),width = 20,height =25)
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,10.5,5.5,33))
par(oma=c(3,7,3,30))

p<-pheatmap(res.sort100a, 
         color=colr, 
         scale="row", 
         cluster_rows = rclust,
         cluster_cols=cclust, 
         clustering_distance_rows = trmethod,
         clustering_distance_cols = trmethod,
         angle_col=cangles, 
         annotation_col = ann_col, 
#         annotation_row=DE_ann_row,
         show_rownames =TRUE,
         fontsize = 25, 
         fontsize_col =25,
         cutree_rows = ctrw,
         cutree_cols = ctrc,
         main = paste("differential expression of top 100DE",Level, "between", 
            comp4[1],"and",comp4[2]),
#          cellwidth=10
         )
    print(p)

dev.off()

}


}else if(heatmap[4]=="complexheatmap"){

if(Level=="crispr.gene"){
Nci<-Nci-1
}
res1<-DE_res[,c((1+Nci):(Nci+r))]
#print(head(res1))

row.names(res1)<-DE_res[,IDcol]


scale_rows<-function (x) 
{
    m = apply(x, 1, mean, na.rm = T)
    s = apply(x, 1, sd, na.rm = T)
    return((x - m)/s)
}
res2<-scale_rows(res1)


expr_col_fun = colorRamp2(c(-2, 0, 2), pcolor)
fname50=paste(filename4,comp4[1],comp4[2],Level,"NBBttest_ComplexHeatmap.pdf",sep="_")

pdf(file = paste(path,fname50,sep="/"))#, width = wth[1], height = hth[1])


column_tree = hclust(dist(t(res2)))
column_order = column_tree$order


ht_opt(
    legend_title_gp = gpar(fontsize = 20, fontface = "bold"), 
    legend_labels_gp = gpar(fontsize = 20), 
    heatmap_column_names_gp = gpar(fontsize = 20),
    heatmap_column_title_gp = gpar(fontsize = 20),
    heatmap_row_title_gp = gpar(fontsize = 20)
)


if(length(ann_row)==0){


if(Level=="crispr.gene"){
tv<-DE_res$gtvalue
}else{
tv<-DE_res$tv
}

TV<-rep("-",length(tv))
for(i in 1:length(tv)){
 if(tv[i]>0){
TV[i]<-"+"
}
}

row_ha =  rowAnnotation(group = TV)

#pvalue_col_fun = colorRamp2(c(0, 2, 4), c("white", "white", "red"))
#pvalue=-log10(DE_res$pvalue)

ht_list = Heatmap(res2, 
          name = "expression", 
          col = expr_col_fun, 
         show_row_names  = rowLab, 
          row_names_rot=0,
         column_names_rot=clangles,
         column_names_gp = grid::gpar(fontsize = 10),
         column_names_centered = TRUE,
         top_annotation =  ann_col, 
         left_annotation=row_ha,
         column_title = "Expression")

}else {

colset<-c("Greens","Red","Blue","Orange","Cyan")
colset2<-list(c("blue", "white", "red"), c("green", "white", "red"),c("orange","white","red"),c("cyan","white","red"),c("yellow","white","purple"))
colset3<-list(c("white", "red"), c("white","green"),c("white","orange"),c("white","cyan"),c("white","purple"))

class<-ann_row[[1]][[1]]
classname<-ann_row[[1]][[2]]
quant<-ann_row[[2]]


if(length(class)>0&length(quant)==0){

cn<-length(class)
class_data<-matrix(NA,dn,cn)
clname<-colnames(DE_res)
for(i in 1:cn){
ind<-is.element(clname,class[i])
j<-which(ind==T)

class_data[,i]<-as.character(DE_res[,j])

}

colnames(class_data)<-class

cn<-length(class)

class_data<-matrix(NA,dn,cn)
clname<-colnames(DE_res)
for(i in 1:cn){
ind<-is.element(clname,class[[i]])
j<-which(ind==T)
class_data[,i]<-as.character(DE_res[,j])
}
colnames(class_data)<-classname
if(length(class)==1){
row_ha = rowAnnotation(X1 = class_data[,1])
names(row_ha)<-classname
}else if(length(class)==2){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2])
names(row_ha)<-classname 
}else if(length(class)==3){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3])
names(row_ha)<-classname
}else if(length(class)==4){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3],X4=class_data[,4])
names(row_ha)<-classname
}else if(length(class)>4){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3],X4=class_data[,4],X5=class_data[,5])
names(row_ha)<-classname
}



ht_list = Heatmap(res2, 
          name = "expression", 
          col = expr_col_fun, 
         show_row_names  = rowLab, 
          row_names_rot=0,
         column_names_rot=clangles,
         column_names_gp = grid::gpar(fontsize = 10),
         column_names_centered = TRUE,
         top_annotation =  ann_col,         
         left_annotation=row_ha,
         column_title = "Expression")

 }else if(length(class)==0&length(quant)>0){


cn2<-length(quant)
pheno_data<-matrix(NA,dn,cn2)
pheno_col<-list()
for(i in 1:cn2){
ind<-is.element(clname,quant[i])
j<-which(ind==T)
pheno_data[,i]<-DE_res[,j]
if(min(pheno_data[,i])<0 && max(pheno_data[,i])>0){

pheno_col[[i]]<-colorRamp2(c(min(pheno_data[,i]), 0, max(pheno_data[,i])), colset2[[i]])

}else if(min(pheno_data[,i])>0){

pheno_col[[i]]<-colorRamp2(c(0,  max(pheno_data[,i])), colset3[[i]])

}else if(max(pheno_data[,i])<0){

pheno_col[[i]]<-colorRamp2(c(min(pheno_data[,i]),0), colset3[[i]])
}
}


ht_list = Heatmap(res2, 
          name = "expression", 
          col = expr_col_fun, 
         show_row_names  = rowLab, 
          row_names_rot=0,
         column_names_rot=clangles,
         column_names_gp = grid::gpar(fontsize = 15),
         column_names_centered = TRUE,
         top_annotation =  ann_col, 
         column_title = "Expression",column_km = 2,row_km = 2)
if(cn2==1){
 ht_list2= Heatmap(pheno_data[,i], name = quant[[1]], col = pheno_col[[1]],show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[1]],column_km = 2)

}else{
for(i in 1:c(cn2-1)){
 ht_list2= Heatmap(pheno_data[,i], name = quant[[i]], col = pheno_col[[i]],show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[i]],column_km = 2)+ 
       Heatmap(pheno_data[,cn2], name = quant[cn2], col = pheno_col[[cn2]], show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[cn2]],column_km = 2) 
    } 
}
 ht_list<-ht_list+ht_list2

     }else{

cn<-length(class)

class_data<-matrix(NA,dn,cn)
clname<-colnames(DE_res)
for(i in 1:cn){
ind<-is.element(clname,class[[i]])
j<-which(ind==T)
class_data[,i]<-DE_res[,j]
}
colnames(class_data)<-classname
if(length(class)==1){
row_ha = rowAnnotation(class = class_data[,1])
}else if(length(class)==2){

row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2])
names(row_ha)<-classname 
}else if(length(class)==3){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3])
names(row_ha)<-classname
#print(names(row_ha))
}else if(length(class)==4){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3],X4=class_data[,4])
names(row_ha)<-classname
}else if(length(class)>4){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3],X4=class_data[,4],X5=class_data[,5])
names(row_ha)<-classname
}



cn2<-length(quant)
pheno_data<-matrix(NA,dn,cn2)
pheno_col<-list()
for(i in 1:cn2){
ind<-is.element(clname,quant[i])
j<-which(ind==T)
pheno_data[,i]<-DE_res[,j]
if(min(pheno_data[,i])<0 && max(pheno_data[,i])>0){

pheno_col[[i]]<-colorRamp2(c(min(pheno_data[,i]), 0, max(pheno_data[,i])), colset2[[i]])

}else if(min(pheno_data[,i])>0){

pheno_col[[i]]<-colorRamp2(c(0,  max(pheno_data[,i])), colset3[[i]])

}else if(max(pheno_data[,i])<0){

pheno_col[[i]]<-colorRamp2(c(min(pheno_data[,i]),0), colset3[[i]])
}
}


ht_list = Heatmap(res2, 
          name = "expression", 
          col = expr_col_fun, 
         show_row_names  = rowLab, 
          row_names_rot=0,
         column_names_rot=90,
         column_names_gp = grid::gpar(fontsize = 10),
         column_names_centered = TRUE,
         top_annotation =  ann_col, 
         left_annotation = row_ha,
         column_title = "Expression",column_km = 2,row_km = 2)
if(cn2==1){
    ht_list3= Heatmap(pheno_data[,1], name = quant[[1]], col = pheno_col[[1]],show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[1]])

}else{
    for(i in 1:c(cn2-1)){
      ht_list3= Heatmap(pheno_data[,i], name = quant[[i]], col = pheno_col[[i]],show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[i]], column_km = 2)+ 
       Heatmap(pheno_data[,cn2], name = quant[cn], col = pheno_col[[cn2]], show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[cn2]], column_km = 2) 
    } 

}

ht_list<-ht_list+ht_list3

    }

}

draw(ht_list, row_km = 2,
    column_title =  paste("differential expression of",dn, "genes between\n",comp4[1],"and",comp4[2]), 
    column_title_gp = gpar(fontsize = 13, fontface = "bold"), 
   heatmap_legend_side = "left")


dev.off()


}else{
 cat("no method for creating heatmap") 
}

}else{
print("no gene selected for heatmap")
}
}

############################################################
#   NanoString data 
############################################################
if(length(dim(nanostring))!=0){
Nci<-nci[5]
r1<-sample1[5]
r2<-sample2[5]
r<-r1+r2
ann_row<-annotation_row[[5]]
ann_col<-annotation_col[[5]]
Colclass<-colclass[[5]]
Rowclass<-rowclass[[5]]
Levels<-levels[5]

data1<-apply(nanostring[,-c(1:Nci)],2,as.numeric, na.rm=TRUE)
data2<-cbind(as.data.frame(nanostring[,c(1:Nci)]),data1)

if(Normal[5]=="deseq2"){
data2<-DESeq2_datanormalized(countdata=data2,nci=Nci,r1=r1,r2=r2,group=comp5)
normal<-"yes"
}else if(Normal[5]=="log2ruv"){
colname<-colnames(data2[,-c(1:Nci)])
ReplicateMatrix<-ruv::replicate.matrix(colname)
dataRUV <- t(log2(data1))

RUVcorrected <- ruv::RUVIII(Y = dataRUV, M = ReplicateMatrix, ctl = c(1:nrow(nanostring)))

RUVcorrected <- t(RUVcorrected)
LowVarGenes <- apply(RUVcorrected, 1, var)
ControlGenes <- which(LowVarGenes < .5)
RUVcorrected <- ruv::RUVIII(Y = dataRUV, M = ReplicateMatrix, ctl = ControlGenes, k = 6)
data1 <- t(RUVcorrected)
data2<-cbind(as.data.frame(nanostring[,c(1:Nci)]),data1)
normal<-"no"

}else if(Normal[5]=="ruv"){

colname<-colnames(data2[,-c(1:Nci)])
ReplicateMatrix<-ruv::replicate.matrix(colname)
dataRUV <- t(data1)
RUVcorrected <- ruv::RUVIII(Y = dataRUV, M = ReplicateMatrix, ctl = c(1:nrow(nanostring)))
RUVcorrected <- t(RUVcorrected)
LowVarGenes <- apply(RUVcorrected, 1, var)
ControlGenes <- which(LowVarGenes < .5)
RUVcorrected <- RUVIII(Y = dataRUV, M = ReplicateMatrix, ctl = ControlGenes, k = 6)
data1 <- t(RUVcorrected)
data2<-cbind(as.data.frame(nanostring[,c(1:Nci)]),data1)
normal<-"no"
}
colname<-colnames(data2[,-c(1:Nci)])
sample_n<-length(colname)
Color_Batches <- c('purple','orange','darkred','blue','chartreuse',
                   'darkgoldenrod4','tan2','darkgreen','red3','darkmagenta',
                   'deeppink','violet','navy','red','dodgerblue')


filename5<-filename[[5]]
fname51=paste(filename5,comp5[1],comp5[2],Levels,"normalized_Boxplot.pdf",sep="_")

pdf(file = paste(path,fname51,sep="/"), width = 15, height = 8)

par(mar = c(6.5,10.5,2.3,1),oma=c(1,1,1,1))
boxplot(data1 - rowMedians(data1, useNames = TRUE), main = '', xlab = '', ylab = '', xaxt = 'n', yaxt = 'n', 
        outline = FALSE, names = FALSE, frame = FALSE, whisklty = 3, whisklwd = 1.5, staplelty = 1, notch = TRUE, boxlwd = 2,
        staplelwd = 0 , boxcol = Color_Batches[factor(colname)],
        border = Color_Batches[factor(colname)], col = 'gray87')
box(lwd = 7, bty = 'l')
#title(paste(normal,'normalized'), line = -2, cex.main = 3.5)
Median_RUV <- apply(data1 - rowMedians(data1,useNames = TRUE), 2, median)
points(c(1:ncol(data1)), Median_RUV, col = Color_Batches[factor(colname)], pch = 19, cex = 1.2)
axis(1, cex.axis = 1, at = c(1, seq(sample_n)), cex.axis = 2.5, lwd.ticks = 6,  mgp = c(3.5,1.6,0))
axis(2, mgp = c(3.5,.9,0), lwd.ticks = 6, las = 1, cex.axis = 3)
mtext('Samples',1 ,line = 5, cex = 3)
mtext('RLE', 2, line = 7, cex = 3.5)
abline(h = 0, col = 'black', lwd = 5, lty = 2)

dev.off()

colname[2]<-"Gene"
colnames(data2)[2]<-"Gene"
res<-mbetattest(X=data2, 
                nci=Nci, 
                na=r1, 
                nb=r2, 
                alpha=0.5, 
                norm=normal, 
                side=sides, 
                level=Levels,
                padjust_methods="TX",
                C=1.222
                 )



ncol1<-ncol(res)
res1<-res[,-c((ncol1-5):ncol1)]
ncol2<-ncol(res1)
res2<-res1[,c((ncol2-c(r1+r2)):ncol2)]
ncol3<-ncol(res2)
mean1<-apply(res2[,c(1:r1)],1, mean)
mean2<-apply(res2[,c(c(r1+1):ncol3)],1, mean)

Lg2FC<-log2((mean1+0.05)/(mean2+0.05))
res$log2FC<-Lg2FC

res<-res[,-1]
fname52=paste(filename5,comp5[1],comp5[2],Levels,"NBBttest_result.csv",sep="_")
write.csv(res,file=paste(path,fname52,sep="/"))

fname53=paste(filename5,comp5[1],comp5[2],Levels,"QC_heatmap.pdf",sep="_")

pdf(file = paste(path,fname53,sep="/"), width = 15, height = 10)
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(2,2,5,5))
par(oma=c(7,1,1,13))
QC(dat=data2, nci=Nci, method = "heatmap", colBarColor=Colclass,log = "log")

dev.off()

fname54=paste(filename5,comp5[1],comp5[2],Levels,"QC_twoway_scatterplot.pdf",sep="_")
pdf(file = paste(path,fname54,sep="/"), width = 25, height = 25)
 
p<-QC(dat=data2, nci=Nci, method = "pair", log = "log")
print(p)
dev.off()


fname55=paste(filename5,comp5[1],comp5[2],"PCAplot.pdf",sep="_")

pdf(file = paste(path,fname55,sep="/"), width = 15, height = 15)
 
g_level=rep(comp5,c(r1,r2))
pp<-QC(dat=data2, nci=Nci, method = "PCA", g_level=g_level)
print(pp)

dev.off()





r<-r1+r2
n<-ncol(res)
m<-Nci+r+6
if(n>m){
Nci<-Nci+1
}

sample_a1<-colnames(data2)[Nci+1] #name of the first sample in conidition 1
sample_an<-colnames(data2)[Nci+r1] #name of the end sample in condition 1
sample_b1<-colnames(data2)[Nci+r1+1] #name of the first sample in condition 2
sample_bn<-colnames(data2)[Nci+r1+r2] # name of the last sample in condition 2

sample_length<-mean(nchar(sample_a1),nchar(sample_an),nchar(sample_b1),
                    nchar(sample_bn)) # average length of r sample names
if(r<=10){
  if(sample_length<=10){
  clangles<-0
  cangles<-"0"
  }else if(sample_length>15&&sample_length<=15){
    clangles<-90 
    cangles<-"90"
  }else{
    clangles<-45 
    cangles<-"45"
  }
}else{
  if (sample_length<=10){
    clangles<-90
    cangles<-"90"
  }else{
    clangles<-45
    cangles<-"45"
  }
}

clname<-tolower(colnames(res))
ind1<-is.element(clname,c("gene_id","geneid"))
IDcola<-which(ind1==TRUE)
clname[ind1]<-"Gene_ID"
ind2<-is.element(clname,c("gene","gene_symbol","symbol","gene.name"))
IDcola<-which(ind2==TRUE)
clname[ind2]<-"Gene"
IDcolb<-which(ind2==TRUE)

colnames(res)<-clname
Gene<-res$Gene
gene<-unique(Gene)

if(length(Gene)==length(gene)){
row.names(res)<-Gene
if(length(dim(ann_row))!=0){
row.names(ann_row)<-Gene
}
IDcol=IDcolb
}else{
row.names(res)<-res$Gene_ID
if(length(dim(ann_row))!=0){
row.names(ann_row)<-res$Gene_ID
}
IDcol=IDcola
}

DE_res<-subset(res,res$padj<fdr)


dn<-nrow(DE_res)


if(dn>10){

rowlab<-ifelse(dn>10&&dn<=100, "yes", "no")
Rowlab<-ifelse(dn>10&&dn<=100, T, F)
rowLab<-ifelse(dn>10&&dn<=100, TRUE, FALSE)

if(heatmap[5]=="myheatmap"){

res1<-subset(res, res$pvalue < 0.05)
m<-nrow(res1)

if(length(Rowclass)!=0){

clname<-colnames(res)
ind<-is.element(clname,Rowclass)
j<-which(ind==T)
class_row<-res1[,j]


k<-length(levels(factor(class_row)))
factors<-levels(factor(class_row))

cols_branches<-rainbow(k)
classrow<-rep(NA,m)

for(i in 1:m){
   for(j in 1:k){
    if(class_row[i]==factors[j]){
    classrow[i]<-cols_branches[j]
      }
    }
  }

}else{
classrow<-NULL
}
#print(classrow)
res$selection<-0
res$selection[which(res$pvalue < 0.05)] = 1

fname55=paste(filename5,comp5[1],comp5[2],Levels,"NBBttest_myheatmap.pdf",sep="_")
pdf(file = paste(path,fname55,sep="/"),width = wth[1],height =hth[1])


myheatmap (dat=res, 
           IDcol=IDcol, 
           nci=Nci, 
           r=r, 
           r1=r1,
           r2=r2, 
           clcex = 3.0,
           colrs=colors, 
           tree=tree,
           method=trmethod,
           rowBarColor=classrow,
           colBarColor=Colclass, 
           labrow=rowlab, 
           labcol="yes", 
           rsort="yes", 
           adjrow=c(0.3, 0.0 ), 
           adjcol = c(0.5, 1.5), 
           rwangle=0, 
           clangle=clangles,
           maptitle=paste("differential expression of ",dn,"genes between", 
                            comp5[1],"and",comp5[2]))

dev.off()

if(dn>=100){

res.sort<-res[order(res$padj),]
res.sort100<-res.sort[c(1:100),]
res.sort100a<-res.sort100[,c((1+Nci):(Nci+r))]
row.names(res.sort100a)<-res.sort100$Gene

fname56=paste(filename5,comp5[1],comp5[2],Levels,"NBBttest_top_100genes_DEgene_myheatmap.pdf",sep="_")
pdf(file = paste(path,fname56,sep="/"),width = wth[2],height =hth[2])
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,5.5,5.5,23))
par(oma=c(5,4,4,20))

myheatmap(res.sort100, 
           IDcol=IDcol, 
           nci=Nci, 
           r=r, 
           r1=r1,
           r2=r2, 
           rwcex = 3.0,
           clcex = 3.0,
           colrs=colors, 
           tree=tree,
           method=trmethod,
           rowBarColor=Rowclass,
           colBarColor=Colclass, 
           labrow="yes", 
           labcol="yes", 
           rsort="yes", 
           adjrow=c(0.0, 0.50 ), 
           adjcol = c(0.5, 1.5), 
           rwangle=0, 
           clangle=clangles,
           maptitle=paste("differential expression of ",100,"genes between", 
                            comp5[1],"and",comp5[2]))
dev.off()

}


}else if(heatmap[5]=="myheatmap2"){

m<-nrow(res)
if(length(Rowclass)!=0){

clname<-colnames(res)

ind<-is.element(clname,Rowclass)
j<-which(ind==T)
class_row<-res[,j]

k<-length(levels(factor(class_row)))
factors<-levels(factor(class_row))
cols_branches<-rainbow(k)
classrow<-rep(NA,m)

for(i in 1:m){
   for(j in 1:k){
    if(class_row[i]==factors[j]){
    classrow[i]<-cols_branches[j]
      }
    }
  }

}else{
classrow<-NULL
}


rowlab<-ifelse(dn>10&&dn<=100, "yes", "no")

res$selection<-0
res$selection[which(res$pvalue < 0.05)] = 1

fname57=paste(filename5,comp5[1],comp5[2],Levels,"NBBttest_myheatmap2.pdf",sep="_")
pdf(file = paste(path,fname57,sep="/"),width = wth[1],height =hth[1])
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,5.5,7.5,23))
par(oma=c(5,4,4,20))

myheatmap2(dat=res,
             IDcol = IDcol,
             nci = Nci,
             r=r,
             colrs = colors,
#             rwcex = 2.0,
             clcex = 3.0,
             x = 10,
             tree = tree,
             method = trmethod,
             ky = 1.5,
             rowBarColor = classrow,
             colBarColor = Colclass,
             labrow = rowlab,
             labcol = "yes",
             rsort = "yes",
#             adjrow = c(0.0, 0.5),
             adjcol = c(0.5, 1.5) ,
             rwangle = 0,
             clangle = clangles,
             maptitle = paste("differential expression of", dn,"genes between", 
                                comp5[1],"and",comp5[2])
             )

dev.off()

if(dn>100){
res$classrow<-classrow
res.sort<-res[order(res$padj),]
res.sort100<-res.sort[c(1:100),]
res.sort100a<-res.sort100[,c((1+Nci):(Nci+r))]
classrow<-res.sort$classrow
row.names(res.sort100a)<-res.sort100$Gene

fname58=paste(filename5,comp5[1],comp5[2],Levels,"NBBttest_top_100genes_DEgene_myheatmap2.pdf",sep="_")
pdf(file = paste(path,fname58,sep="/"),width = wth[2],height =hth[2])
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,5.7,8.5,1.3))
par(oma=c(5,4,8,13))

myheatmap2(res.sort100, 
           IDcol=IDcol, 
           nci=Nci, 
           r=r, 
           rwcex = 3.0,
           clcex = 5.0,
           colrs=colors, 
           tree=tree,
           method=trmethod,
           rowBarColor=classrow,
           colBarColor=Colclass, 
           labrow="yes", 
           labcol="yes", 
           rsort="yes", 
           adjrow=c(0.0, 0.50 ), 
           adjcol = c(0.5, 1.5), 
           rwangle=0, 
           clangle=clangles,
           maptitle=paste("differential expression of 100 genes between", 
                            comp5[1],"and",comp5[2]))
dev.off()

}




}else if(heatmap[5]=="pheatmap"){


#DE_res<-subset(res,res$pvalue<0.05)

res1<-as.matrix(DE_res[,c((1+Nci):(Nci+r))])

row.names(ann_col)<-colnames(res1)

rowlab<-ifelse(dn>10&&dn<=100, T, F)

if(length(ann_row)!=0){

cn<-length(ann_row)
class_data<-matrix(NA,dn,cn)
clname<-colnames(DE_res)
ann_row<-tolower(ann_row)
for(i in 1:cn){
ind<-is.element(clname,ann_row[i])
j<-which(ind==T)

if(length(j)==0){
stop("no column name in data matchs with row annotation")
}else{
class_data[,i]<-DE_res[,j]
}
}


res$selection<-0
res$selection[which(res$pvalue < 0.05)] = 1

DE_ann_row<-data.frame(class_data)
colnames(DE_ann_row)<-ann_row
row.names(DE_ann_row)<-row.names(DE_res)

}else{

tv<-DE_res$tv

TV<-rep("-",length(tv))
for(i in 1:length(tv)){
 if(tv[i]>0){
TV[i]<-"+"
}
}

DE_ann_row <-data.frame("Code_Class"=TV)

row.names(DE_ann_row)<-row.names(DE_res)

}

if(tree=="both"){
cclust=TRUE
rclust=TRUE
}else if(tree=="row"){
cclust=FALSE
rclust=TRUE
}else if(tree=="culumn"){
cclust=TRUE
rclust=FALSE
}

fname59=paste(filename5,comp5[1],comp5[2],Levels,"NBBttest_pheatmap.pdf",sep="_")
pdf(file = paste(path,fname59,sep="/"),width =20)
oldpar <- par(no.readonly =TRUE)
on.exit(par(oldpar))
par(mar=c(7.5,5.5,3.5,1.2))
par(oma=c(7,1,1,1))

p<-pheatmap(res1, 
         color=colr, 
         scale="row", 
         cluster_rows = rclust,
         cluster_cols=cclust, 
         clustering_distance_rows = trmethod,
         clustering_distance_cols = trmethod,
         angle_col=cangles, 
         annotation_col = ann_col, 
         annotation_row=DE_ann_row,
         show_rownames =Rowlab,
         cutree_rows = ctrw,
         cutree_cols = ctrc,
         main = paste("differential expression of",dn, "genes between",comp5[1],"and",comp5[2]))
    print(p)

dev.off()


if(dn>=100){

DE_res<-cbind(DE_res,as.data.frame(DE_ann_row))

DE_res.sort<-DE_res[order(DE_res$pvalue),]

DE_res.sort100<-DE_res.sort[c(1:100),]
#print(DE_res.sort100[1:10,])
rn<-ncol(DE_res.sort100)

res.sort100a<-DE_res.sort100[,c((1+Nci):(Nci+r))]
row.names(res.sort100a)<-row.names(DE_res.sort100)

DE_ann_row<-DE_res.sort100[,rn]

DE_ann_row <-data.frame(DE_ann_row)

row.names(DE_ann_row)<-row.names(DE_res.sort100)



fname60=paste(filename5,comp5[1],comp5[2],Levels,"NBBttest_top_100genes_DEgene_pheatmap.pdf",sep="_")
pdf(file = paste(path,fname60,sep="/"),width =20, height =25)

#par(mar=c(7.5,5.5,1.5,13))
#par(oma=c(7,1,1,10))

p<-pheatmap(res.sort100a, 
         color=colr, 
         scale="row", 
         cluster_rows = rclust,
         cluster_cols=cclust, 
         clustering_distance_rows = trmethod,
         clustering_distance_cols = trmethod,
         angle_col="0", 
         annotation_col = ann_col, 
         annotation_row=DE_ann_row,
         show_rownames =TRUE,
         fontsize = 10, 
         fontsize_col =20,
         cutree_rows = ctrw,
         cutree_cols = ctrc,
         main = paste("differential expression of top100 genes between", 
            comp5[1],"and",comp5[2])
#          cellwidth=5
         )
    print(p)

dev.off()

}


}else if(heatmap[5]=="complexheatmap"){

res1<-DE_res[,c((1+Nci):(Nci+r))]
#row.names(res1)<-DE_res[,IDcol]

scale_rows<-function (x) 
{
    m = apply(x, 1, mean, na.rm = T)
    s = apply(x, 1, sd, na.rm = T)
    return((x - m)/s)
}

res2<-scale_rows(res1)

expr_col_fun = colorRamp2(c(-2, 0, 2), pcolor)
fname60a=paste(filename5,comp5[1],comp5[2],Levels,"NBBttest_ComplexHeatmap.pdf",sep="_")

pdf(file = paste(path,fname60a,sep="/"), width = wth[1], height = hth[1])


column_tree = hclust(dist(t(res2)))
column_order = column_tree$order


ht_opt(
    legend_title_gp = gpar(fontsize = 20, fontface = "bold"), 
    legend_labels_gp = gpar(fontsize = 20), 
    heatmap_column_names_gp = gpar(fontsize = 20),
    heatmap_column_title_gp = gpar(fontsize = 20),
    heatmap_row_title_gp = gpar(fontsize = 20)
)


if(length(ann_row)==0){
tv<-DE_res$tv

TV<-rep("Down",length(tv))
for(i in 1:length(tv)){
 if(tv[i]>0){
TV[i]<-"Up"
}
}

row_ha =  rowAnnotation(group = TV)

ht_list = Heatmap(res2, 
          name = "expression", 
          col = expr_col_fun, 
         show_row_names  = rowLab, 
          row_names_rot=0,
         column_names_rot=clangles,
         column_names_gp = grid::gpar(fontsize = 15),
         column_names_centered = TRUE,
         top_annotation =  ann_col, 
         left_annotation=row_ha,
         column_title = "Expression")

}else {

colset<-c("Greens","Red","Blue","Orange","Cyan")
colset2<-list(c("blue", "white", "red"), c("green", "white", "red"),c("orange","white","red"),c("cyan","white","red"),c("yellow","white","purple"))
colset3<-list(c("white", "red"), c("white","green"),c("white","orange"),c("white","cyan"),c("white","purple"))

class<-tolower(ann_row[[1]][[1]])
classname<-ann_row[[1]][[2]]
quant<-ann_row[[2]][[1]]

if(length(class)>0&length(quant)==0){

cn<-length(class)
class_data<-matrix(NA,dn,cn)
clname<-colnames(DE_res)
for(i in 1:cn){
ind<-is.element(clname,class[i])
j<-which(ind==T)
class_data[,i]<-DE_res[,j]
}

colnames(class_data)<-class

cn<-length(class)

class_data<-matrix(NA,dn,cn)
clname<-colnames(DE_res)

for(i in 1:cn){

ind<-is.element(clname,class[[i]])
j<-which(ind==T)
class_data[,i]<-DE_res[,j]
}
colnames(class_data)<-classname
if(length(class)==1){
row_ha = rowAnnotation(class = class_data[,1])
}else if(length(class)==2){

row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2])
names(row_ha)<-classname 
}else if(length(class)==3){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3])
names(row_ha)<-classname
}else if(length(class)==4){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3],X4=class_data[,4])
names(row_ha)<-classname
}else if(length(class)>4){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3],X4=class_data[,4],X5=class_data[,5])
names(row_ha)<-classname
}



ht_list = Heatmap(res2, 
          name = "expression", 
          col = expr_col_fun, 
          show_row_names  = rowLab, 
          row_names_rot=0,
          column_names_rot=clangles,
          column_names_gp = grid::gpar(fontsize = 15),
          column_names_centered = TRUE,
          top_annotation =  ann_col,         
          left_annotation=row_ha,
          column_title = "Expression")

 }else if(length(class)==0&length(quant)>0){


cn2<-length(quant)
pheno_data<-matrix(NA,dn,cn2)
pheno_col<-list()
for(i in 1:cn2){
ind<-is.element(clname,quant[i])
j<-which(ind==T)
pheno_data[,i]<-DE_res[,j]
if(min(pheno_data[,i])<0 && max(pheno_data[,i])>0){

pheno_col[[i]]<-colorRamp2(c(min(pheno_data[,i]), 0, max(pheno_data[,i])), colset2[[i]])

}else if(min(pheno_data[,i])>0){

pheno_col[[i]]<-colorRamp2(c(0,  max(pheno_data[,i])), colset3[[i]])

}else if(max(pheno_data[,i])<0){

pheno_col[[i]]<-colorRamp2(c(min(pheno_data[,i]),0), colset3[[i]])
}
}


ht_list = Heatmap(res2, 
          name = "expression", 
          col = expr_col_fun, 
         show_row_names  = rowLab, 
          row_names_rot=0,
         column_names_rot=clangles,
         column_names_gp = grid::gpar(fontsize = 15),
         column_names_centered = TRUE,
         top_annotation =  ann_col, 
         column_title = "Expression")
if(cn2==1){
 ht_list2= Heatmap(pheno_data[,i], name = quant[[1]], col = pheno_col[[1]],show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[1]])

}else{
for(i in 1:c(cn2-1)){
 ht_list2= Heatmap(pheno_data[,i], name = quant[[i]], col = pheno_col[[i]],show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[i]])+ 
       Heatmap(pheno_data[,cn2], name = quant[cn2], col = pheno_col[[cn2]], show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[cn2]]) 
    } 
}
 ht_list<-ht_list+ht_list2

     }else{

cn<-length(class)

class_data<-matrix(NA,dn,cn)
clname<-colnames(DE_res)
for(i in 1:cn){
ind<-is.element(clname,class[[i]])
j<-which(ind==T)
class_data[,i]<-DE_res[,j]
}
colnames(class_data)<-classname
if(length(class)==1){
row_ha = rowAnnotation(class = class_data[,1])
}else if(length(class)==2){

row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2])
names(row_ha)<-classname 
}else if(length(class)==3){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3])
names(row_ha)<-classname
#print(names(row_ha))
}else if(length(class)==4){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3],X4=class_data[,4])
names(row_ha)<-classname
}else if(length(class)>4){
row_ha = rowAnnotation(X1 = class_data[,1],X2=class_data[,2],X3=class_data[,3],X4=class_data[,4],X5=class_data[,5])
names(row_ha)<-classname
}



cn2<-length(quant)
pheno_data<-matrix(NA,dn,cn2)
pheno_col<-list()
for(i in 1:cn2){
ind<-is.element(clname,quant[i])
j<-which(ind==T)
pheno_data[,i]<-DE_res[,j]
if(min(pheno_data[,i])<0 && max(pheno_data[,i])>0){

pheno_col[[i]]<-colorRamp2(c(min(pheno_data[,i]), 0, max(pheno_data[,i])), colset2[[i]])

}else if(min(pheno_data[,i])>0){

pheno_col[[i]]<-colorRamp2(c(0,  max(pheno_data[,i])), colset3[[i]])

}else if(max(pheno_data[,i])<0){

pheno_col[[i]]<-colorRamp2(c(min(pheno_data[,i]),0), colset3[[i]])
}
}


ht_list = Heatmap(res2, 
          name = "expression", 
          col = expr_col_fun, 
         show_row_names  = rowLab, 
          row_names_rot=0,
         column_names_rot=clangles,
         column_names_gp = grid::gpar(fontsize = 15),
         column_names_centered = TRUE,
         top_annotation =  ann_col, 
         left_annotation = row_ha,
         column_title = "Expression")
if(cn2==1){

    ht_list3= Heatmap(pheno_data[,1], name = quant[[1]], col = pheno_col[[1]],show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[1]])

}else{

    for(i in 1:c(cn2-1)){
      ht_list3= Heatmap(pheno_data[,i], name = quant[[i]], col = pheno_col[[i]],show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[i]])+ 
       Heatmap(pheno_data[,cn2], name = quant[cn], col = pheno_col[[cn2]], show_column_names=FALSE,
        cluster_columns = FALSE, column_title = quant[[cn2]]) 
    } 

}

ht_list<-ht_list+ht_list3

    }

}

draw(ht_list, row_km = 2,
    column_title =  paste("differential expression of",dn, "genes between",comp5[1],"and",comp5[2]), 
    column_title_gp = gpar(fontsize = 20, fontface = "bold"), 
   heatmap_legend_side = "left")


dev.off()

}else{
 cat("no method for creating heatmap") 
}

}else{
print("no gene selected for heatmap")
}
}

}


