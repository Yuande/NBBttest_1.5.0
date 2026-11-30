mbetattest<-
    function(X, nci, na, nb, alpha=0.05, norm="no",
                   side="both", level="sgRNA",padjust_methods,C=1.222){
        
  #     X<-as.data.frame(X)
  cn<-ncol(X)
  rn<-nrow(X)
  if(is.element(tolower(side),c("up","left"))){
    side<-"up"
  }else if(is.element(tolower(side),c("down","rigth"))){
    side<-"down"
  }

        #	X<- X[with(X, order(Gene)), ]
        colname<-tolower(colnames(X))
    
         genename<-c("gene","genes","gene name","gene_name","name","gene_symbol","Gene","Genes",
                     "gene symbol")
                    
       geneid<-c("geneid","gene_id","gene id","sgrna","sgrna_id","grna","transcriptid","transcript_id",
                  "gene_ID","Gene_ID", "ID","id","gene.ID","GeneID",
                 "grna_id","polya","polya_id","polyid","individualid", "chip_id",
                 "chipid","atacseq","peakid","peak_id","grnaid","isoform",
                 "isoformid","isoform_id")

        indx<-is.element(colname, genename)
        jj<-which(indx==TRUE)

        if(length(jj)==0){
            Gene<-paste("gene", seq(nrow(X)),sep="_")	
            X<-cbind(as.data.frame(Gene), X)
            nci<-nci+1
            
        }else if(length(jj)==1){
            colnames(X)[jj]<-"Gene"
        }else if(length(jj)>1){
            colnames(X)[jj[2]]<-"Gene"	
        }
        
        indx<-is.element(colname, geneid)
        jj<-which(indx==TRUE)
        
        if(length(jj)==0){
            Gene_id<-paste("Gene",seq(nrow(X)),sep="_")
            X<-cbind(as.data.frame(Gene_id), X)
            nci<-nci+1
            
        }else if(length(jj)==1){
            colnames(X)[jj]<-"Gene_id"
        }else if(length(jj)>1){
            colnames(X)[jj[2]]<-"Gene_id"
        }
       
         sm<-apply(X[, c((nci+1) : ncol(X))],1, sum)
         X<-subset(X, sm>0&!is.na(sm))
#         X<-na.omit(X[,c(nci+1,ncol(X))])

        if(norm=="lg2"){	
            NX<-normalized(dat=X, nci=nci, m=0,lg2="yes")
        }else if(norm=="yes"){
            NX<-normalized(dat=X, nci=nci, m=0)
    #         if (nci==1){
    #          NX<-cbind(as.data.frame(row.names(NX)),NX)
    #        }
        }else{	
            NX<-X	
        }
        
    #   NX<-cbind(as.data.frame(row.names(NX)),NX)
         if (ncol(NX) < ncol(X)) {
           # Find matching metadata records from original X data frame
           meta_cols <- X[row.names(NX), 1:nci, drop = FALSE]
           NX <- cbind(meta_cols, NX)
         } else {
           # If NX already includes the columns, ensure row names are set
           row.names(NX) <- row.names(X)
         }
        
        rn<-nrow(NX)

        if(rn>=10000){
            m<-sample(rn, 10000)
            w<-omega(XX=NX[m,], nci=nci, 
                     r1=na, r2=nb, sn=4, alpha=alpha)
        }else if(rn<10000&rn>=5000){
            w<-omega(XX=NX, nci=nci, r1=na, 
                     r2=nb, sn=8, alpha=alpha)
        }else if(rn<5000&rn>=1000){
            w<-omega(XX=NX, nci=nci, r1=na, 
                     r2=nb, sn=15, alpha=alpha)		
        }else if(rn<1000&rn>=500){
            w<-omega(XX=NX, nci=nci, r1=na, 
                     r2=nb, sn=20, alpha=alpha)			
        }else{
            w<-omega(XX=NX, nci=nci, r1=na, 
                     r2=nb, sn=30, alpha=alpha)			
        }
        
        Betattest<-gbetattest(xx=NX, W=w, nci=nci,
         na=na, nb=nb,level=level, padjust_methods,C=1.222,side=side)
        res<-cbind(Betattest, w)
        res<-as.data.frame(res)

        return(res)
        
    }
