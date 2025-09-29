
## packages

library(ROCR)
library(caret)
library(caTools)

library(mlbench)
library(ROSE)
require(switchBox)

library(Biobase)


### sample data

fpkm_matrix <- readRDS('fpkm_matrix.rds')

count_matrix <- readRDS('count_matrix.rds')

metadata <- readRDS('metadata.rds')

### functions


### InfectDiagno

### training

bagging_train<-function(train_data,train_data_lable,fold){
  
  sample_num<-length(train_data_lable)
  
  classifier_bagging<-list()
  
  getTSP_bagging<-list()
  
  TSPscore_bagging<-list()
  
  for(k in 1:fold){
    #k<-1
    print(k)
    set.seed(k)
    random_index<-sample(1:sample_num, sample_num, replace = TRUE)
    
    random_data<-train_data[,random_index]
    
    random_lable<-train_data_lable[random_index]
    
    classifier_k <- SWAP.Train.KTSP(random_data, random_lable)
    
    classifier_k$TSPs->getTSP_k
    
    classifier_k$score->TSPscore_k
    
    classifier_bagging[[k]]<-classifier_k
    getTSP_bagging[[k]]<-getTSP_k
    
    TSPscore_bagging[[k]]<-TSPscore_k
    
  }
  
  bagging_classifier<-list(classifier_bagging=classifier_bagging,getTSP_bagging=getTSP_bagging,TSPscore_bagging=TSPscore_bagging)
  
  return(bagging_classifier)
}


### training 
fold<-10


int_name<-intersect(colnames(fpkm_matrix),rownames(metadata))

fpkm_new<-fpkm_matrix[,int_name]

clin_new<-metadata[int_name,]

bac_id<-which(clin_new$group%in%c("bacteria",'bacteria_tb'))

viral_id<-which(clin_new$group=="viral")

noNIF_id<-which(clin_new$group=="noNIF")

fungus_id <- which(clin_new$group=="fungus")


###
## classify

bagging_classify<-function(vali_data,bagging_classifier){
  
  times<-length(bagging_classifier$classifier_bagging)
  
  predict_bagging_vali<-matrix(data=NA, nrow = ncol(vali_data), ncol = times)
  
  predict_bagging_vali_s<-matrix(data=NA, nrow = ncol(vali_data), ncol = times)
  
  for(w in 1:times){
    #print(w)
    #w<-11
    valiPrediction_w <- SWAP.KTSP.Classify(vali_data, bagging_classifier$classifier_bagging[[w]])
    
    valiPrediction_s <- SWAP.KTSP.Statistics(vali_data, bagging_classifier$classifier_bagging[[w]])
    tr_vali_w<-as.character(valiPrediction_w)
    
    predict_bagging_vali[,w]<-tr_vali_w
    
    
    nrow(bagging_classifier$classifier_bagging[[w]]$TSPs)->pair_num
    
    predict_bagging_vali_s[,w]<-valiPrediction_s$statistics/(pair_num/2)
    
  }
  
  
  #predict_bagging<-as.data.frame(predict_bagging)
  predict_bagging_vali<-apply(predict_bagging_vali,2,as.numeric)
  rownames(predict_bagging_vali)<-colnames(vali_data)
  
  
  predict_bagging_average_vali<-apply(predict_bagging_vali,1,mean)
  
  #table(predict_bagging_average_vali,vali_data_lable)
  
  
  ##statistics score#
  sample_score<-apply(predict_bagging_vali_s,1,sum)
  #table(sample_score,vali_data_lable)
  
  sample_score_int<-round(sample_score,3)
  
  
  bagging_score<-sample_score_int
  
  return(bagging_score)
  
}

##infect data
clin_new_infect<-clin_new[c(noNIF_id,bac_id,viral_id,fungus_id),]

group_new_infect_label <- clin_new_infect$group

bagging_classifier_infect<-bagging_train(fpkm_new, as.factor(group_new_infect_label),fold)

results_infect <- bagging_classify(fpkm_new,bagging_classifier_infect)

##bacteria
group_new_bvf<-clin_new[c(bac_id,viral_id,fungus_id),]$group

group_new_bvf_label<-group_new_bvf

fpkm_new_bvf<-fpkm_new[,c(bac_id,viral_id,fungus_id)]

group_new_b_label<-group_new_bvf_label

group_new_b_label[which(group_new_b_label!="bacteria")]<-"other_infect"


fold<-10

fpkm_new_bvf_num<-as.matrix(fpkm_new_bvf)

bagging_classifier_b<-bagging_train(fpkm_new_bvf_num, as.factor(group_new_b_label),fold)

results_score_b<-bagging_classify(fpkm_new_bvf_num,bagging_classifier_b)

#table(results_ss,valida_data_lable_idam_ss)

## viral

group_new_v_label<-group_new_bvf_label

group_new_v_label[which(group_new_v_label!="viral")]<-"other_infect"


fold<-10

fpkm_new_bvf_num<-as.matrix(fpkm_new_bvf)

bagging_classifier_v<-bagging_train(fpkm_new_bvf_num, as.factor(group_new_v_label),fold)

results_score_v<-bagging_classify(fpkm_new_bvf_num,bagging_classifier_v)

## fungal 
group_new_f_label<-group_new_bvf_label

group_new_f_label[which(group_new_f_label!="fungus")]<-"other_infect"

library(dplyr)

test <- clin_new[which(clin_new$group == 'fungus' | clin_new$group == 'noNIF'),]

test1 <- test[which(test$group == 'fungus'),]

down <- sample_n(test1, 100, replace = TRUE)


clin_new_fungal <- rbind(clin_new[c(bac_id,viral_id,fung_id),],down)

group_new_bvf_label_fungal<-clin_new_fungal$group

fpkm_new_bvf_fungal <- fpkm_new_bvf[,c(down$number)]


fpkm_new_bvf_fungal_n <- cbind(fpkm_new_bvf,fpkm_new_bvf_fungal)

group_new_bvf_label_fungal[which(group_new_bvf_label_fungal!="fungus")]<-"other_infect"

fold<-10

fpkm_new_bvf_num<-as.matrix(fpkm_new_bvf_fungal_n)


bagging_classifier_f<-bagging_train(fpkm_new_bvf_num, as.factor(group_new_bvf_label_fungal),fold)

results_score_f<-bagging_classify(fpkm_new_bvf_num,bagging_classifier_f)


##
## cut
cut_class<-function(bagging_result,cutoff){
  cfv<-cutoff
  results_bagging<-bagging_result
  
  results_bagging[which(bagging_result<=-cfv)]<-0
  
  results_bagging[which(bagging_result>=cfv)]<-1
  
  results_bagging[intersect(which(bagging_result>=-cfv),which(bagging_result<=cfv))]<-"ambiguous"
  
  return(results_bagging)
}



roc(as.factor(group_new_infect_label), results_infect, plot=TRUE, print.thres=TRUE, print.auc=TRUE) 

cutvalue <- -1  ## ROC decide

results_ss_class<-cut_class(results_infect,cutvalue)


roc(as.factor(group_new_b_label), results_score_b, plot=TRUE, print.thres=TRUE, print.auc=TRUE)

cutvalue <- -4

results_b_class<-cut_class(results_score_b,cutvalue)

roc(as.factor(group_new_v_label), results_score_v, plot=TRUE, print.thres=TRUE, print.auc=TRUE)

cutvalue <- 4

results_v_class<-cut_class(results_score_v,cutvalue)


roc(as.factor(group_new_bvf_label_fungal), results_score_f, plot=TRUE, print.thres=TRUE, print.auc=TRUE)


### get genes

get_bagging_gene<-function(bagging_classifier){
  
  pair_name<-c()
  pair_gene<-c()
  
  #get gene pair and name
  
  bcr<-bagging_classifier$classifier_bagging
  
  #bcr<-bagging_classifier_ss$classifier_bagging
  
  
  for(u in 1:length(bcr)){
    
    pair_name<-c(pair_name,rownames(bcr[[u]]$TSPs))
    
    pair_gene<-c(pair_gene,as.character(bcr[[u]]$TSPs))
  }
  
  pair_gene_u<-unique(pair_gene)
  
  pair_name_u<-unique(pair_name)
  
  all_gene<-list(pair=pair_name,gene=pair_gene,pair_unique=pair_name_u,gene_unique=pair_gene_u)
  
  return(all_gene)
  
  
  
}

## infect
get_bagging_gene(bagging_classifier_infect) -> gene_infect


### get degs
library(DESeq2)
metadata$group <- gsub('bacteria|bacteria_tb|viral|fungus','infect',metadata$group)

dds <-  DESeqDataSetFromMatrix(countData = count_matrix,colData = metadata, design = ~group)

dds <- DESeq(dds)

res = results(dds, contrast=c('group',"noNIF", "infect"))

res = res[order(res$pvalue),]

summary(res)

diff_gene_Group <- subset(res, padj < 0.05 & abs(log2FoldChange) > 1)

##
library(ggVolcano)

library(ggrepel)

cut_off_FDR =0.05 

cut_off_log2FC =1 

infection_pmatrix <- as.data.frame(res)

infection_pmatrix$Sig = ifelse(infection_pmatrix$pvalue < cut_off_FDR &    
                                 
                                 abs(infection_pmatrix$log2fc) >= cut_off_log2FC,  
                               
                               ifelse(infection_pmatrix$log2fc > cut_off_log2FC ,'Up','Down'),'no')


table(infection_pmatrix$Sig)

infection_pmatrix$row <- rownames(infection_pmatrix)

infection_pmatrix$pvalue <- as.numeric(infection_pmatrix$pvalue)

infection_pmatrix$log2fc <- as.numeric(infection_pmatrix$log2fc)


ggplot(data = infection_pmatrix, 
       
       aes(x = log2fc, 
           
           y = -log10(pvalue))) + 
  
  geom_point(alpha = 0.4, size = 1, 
             
             aes(color = -log10(pvalue))) +     
  
  ylab("-log10(Pvalue)") +               
  scale_color_gradientn(values = seq(0,1,0.1),
                        
                        colors = c("#39489f","#39bbec","#f9ed36","#f38466","#b81f25"))+
  
  scale_size_continuous(range = c(0,1))+
  
  geom_vline(xintercept = c(-1, 1), lty = 4, col = "black", lwd = 0.8) +  
  
  geom_hline(yintercept = -log10(0.05), lty = 4, col = "black", lwd = 0.8) +  
  
  theme_bw()+  
  geom_label_repel(data = infection_pmatrix, aes(label = label),
                   
                   size = 3,                           
                   
                   point.padding = unit(2, "lines"), 
                   
                   show.legend = FALSE,              
                   
                   min.segment.length = 0,
                   
                   force_pull = 3,
                   
                   max.overlaps = 10000) 

### GO

infection_pmatrix_up <- infection_pmatrix[c(which(infection_pmatrix$Sig=="Up")),]


gene_infection_go <- rownames(infection_pmatrix_up)

library(clusterProfiler)

ego_ALL_down <- enrichGO(gene = gene_infection_go,
                         
                         OrgDb = "org.Hs.eg.db",
                         
                         keyType = "SYMBOL",
                         
                         ont = "BP",
                         
                         pAdjustMethod = "BH",
                         
                         pvalueCutoff = 0.01,
                         
                         qvalueCutoff = 0.05)

ego_ALL_down <- data.frame(ego_ALL_down)

ego_ALL_down <- ego_ALL_down[order(ego_ALL_down$p.adjust),]

ego_ALL_top10 <- ego_ALL_down[c(1:10),]


ego_ALL_top10$Description <- factor(ego_ALL_top10$Description,levels = ego_ALL_top10$Description)

ggplot(ego_ALL_top10,aes(y=Count,x=Description,fill=-log(p.adjust))) + 
  
  geom_bar(stat="identity",position = "dodge") +
  
  coord_flip() + 
  
  theme_bw() +
  
  scale_fill_gradient(high = '#FFCC33',low = '#CC6666') +
  
  theme(plot.title = element_text(hjust = 0.5),
        
        strip.text.y = element_text(size = 11),
        
        legend.position="right",
        
        legend.title = element_text(size=11),
        
        legend.text = element_text(size=11))


### xcell
library(xCell) 

xCellAnalysis(fpkm_new)->rna_cell

rna_cell <- as.data.frame(rna_cell)

infection_pmatrix <- matrix(data = NA,nrow = nrow(rna_cell),ncol = 4)

for(i in 1:nrow(rna_cell)){
  
  t.test(rna_cell[i,noNIF_id],rna_cell[i,c(bac_id,viral_id,fungus_id)]) -> ptest
  
  ptest$p.value -> infection_pmatrix[i,1]
  
  ptest$estimate -> infection_pmatrix[i,c(2:3)]
  
  ptest$statistic -> infection_pmatrix[i,4]
  
  if(infection_pmatrix[i,4]>0){infection_pmatrix[i,4] <- "down"}else{infection_pmatrix[i,4] <- "up"}
}
infection_pmatrix <- as.data.frame(infection_pmatrix)

colnames(infection_pmatrix) <- c('pvalue','nonif','nif','state')

rownames(infection_pmatrix) <- rownames(rna_cell)

infection_pmatrix <- infection_pmatrix[order(infection_pmatrix$pvalue),]


infection_pmatrix_up <- infection_pmatrix[c(which(infection_pmatrix$state=="up")),]

infection_topgenes <- rownames(infection_pmatrix_up)[1:30]

## bacteria sign genes
bacteria_pmatrix <- matrix(data = NA,nrow = nrow(rna_cell),ncol = 4)

for(i in 1:nrow(rna_cell)){
  
  t.test(rna_cell[i,bac_id],rna_cell[i,c(viral_id,fungus_id)]) -> ptest
  
  ptest$p.value -> bacteria_pmatrix[i,1]
  
  ptest$estimate -> bacteria_pmatrix[i,c(2:3)]
  
  ptest$statistic -> bacteria_pmatrix[i,4]
  
  if(bacteria_pmatrix[i,4]>0){bacteria_pmatrix[i,4] <- "up"}else{bacteria_pmatrix[i,4] <- "down"}
}
bacteria_pmatrix <- as.data.frame(bacteria_pmatrix)

colnames(bacteria_pmatrix) <- c('pvalue','bacteria','others','state')

rownames(bacteria_pmatrix) <- rownames(rna_cell)

bacteria_pmatrix <- bacteria_pmatrix[order(bacteria_pmatrix$pvalue),]

bacteria_pmatrix_up <- bacteria_pmatrix[c(which(bacteria_pmatrix$state=="up")),]


##viral sign genes
viral_pmatrix <- matrix(data = NA,nrow = nrow(rna_cell),ncol = 4)

for(i in 1:nrow(rna_cell)){
  
  t.test(rna_cell[i,viral_id],rna_cell[i,c(bac_id,fungus_id)]) -> ptest
  
  ptest$p.value -> viral_pmatrix[i,1]
  
  ptest$estimate -> viral_pmatrix[i,c(2:3)]
  
  ptest$statistic -> viral_pmatrix[i,4]
  
  if(viral_pmatrix[i,4]>0){viral_pmatrix[i,4] <- "up"}else{viral_pmatrix[i,4] <- "down"}
  
}
viral_pmatrix <- as.data.frame(viral_pmatrix)

colnames(viral_pmatrix) <- c('pvalue','viral','others','state')

rownames(viral_pmatrix) <- rownames(rna_cell)

viral_pmatrix <- viral_pmatrix[order(viral_pmatrix$pvalue),]

viral_pmatrix_up <- viral_pmatrix[c(which(viral_pmatrix$state=="up")),]

viral_topgenes <- rownames(viral_pmatrix_up)[1:30]


## fungus sign genes
fungus_pmatrix <- matrix(data = NA,nrow = nrow(rna_cell),ncol = 4)

for(i in 1:nrow(rna_cell)){
  
  t.test(rna_cell[i,fungus_id],rna_cell[i,c(bac_id,viral_id)]) -> ptest
  
  ptest$p.value -> fungus_pmatrix[i,1]
  
  ptest$estimate -> fungus_pmatrix[i,c(2:3)]
  
  ptest$statistic -> fungus_pmatrix[i,4]
  
  if(fungus_pmatrix[i,4]>0){fungus_pmatrix[i,4] <- "up"}else{fungus_pmatrix[i,4] <- "down"}
}
fungus_pmatrix <- as.data.frame(fungus_pmatrix)

colnames(fungus_pmatrix) <- c('pvalue','fungus','others','state')

rownames(fungus_pmatrix) <- rownames(rna_cell)

fungus_pmatrix <- fungus_pmatrix[order(fungus_pmatrix$pvalue),]

fungus_pmatrix_up <- fungus_pmatrix[c(which(fungus_pmatrix$state=="up")),]

fungus_topgenes <- rownames(fungus_pmatrix)[1:100]



##Monocytes bacteria
rna_cell_boxplot <- as.data.frame(t(rna_cell))

rna_cell_boxplot <- rna_cell_boxplot[c(rownames(metadata)),]

rna_cell_boxplot$group <- metadata$group

rna_cell_boxplot$group <- gsub('bacteria_tb','bacteria',rna_cell_boxplot$group)

ggplot(rna_cell_boxplot,aes(x=group, y=NKT,color=group))+ #scale_y_log10(limits = c(1, 100))+ 
  
  geom_boxplot(color = c('#ECA8A9','#74AED4','#D3E2B7','#CFAFD4'),size=1,width = 0.5,outlier.colour = NA) + theme_bw()+ 
  
  theme(panel.grid = element_blank(),
        
        panel.background = element_blank(),
        
        axis.line = element_line(),
        
        axis.text.x = element_text(size=12,color="black", face= "bold",angle=45,hjust = 1),
        
        axis.text.y = element_text(size=12, color="black", face= "bold"),
        
        plot.title = element_text(size=12,color="black", face= "bold",hjust=0))+
  #geom_jitter(width = 0.2,show.legend =F,size=1.2) +
  scale_color_manual(values=c('#ECA8A9','#74AED4','#D3E2B7','#CFAFD4'))+
  
  labs(x="",y="",title="NKT")+
  
  geom_signif(comparisons = list(c("bacteria", "noNIF"),
                                 
                                 c("bacteria", "fungus"),
                                 
                                 c("bacteria", "viral")),y_position=c(0.8,0.9,1),tip_length = 0,map_signif_level=TRUE)+
  ylim(0,1.2)+
  theme(strip.text.x = element_text(size = 12, colour = "black"))+
  
  theme(strip.background.x = element_rect(fill = "lightgrey")) 

colnames(rna_cell_boxplot) <- gsub('-','_',colnames(rna_cell_boxplot))

ggplot(rna_cell_boxplot,aes(x=group, y=B_cells,color=group))+ #scale_y_log10(limits = c(1, 100))+ 
  
  geom_boxplot(color = c('#ECA8A9','#74AED4','#D3E2B7','#CFAFD4'),size=1,width = 0.5,outlier.colour = NA) + theme_bw()+ 
  
  theme(panel.grid = element_blank(),
        
        panel.background = element_blank(),
        
        axis.line = element_line(),
        
        axis.text.x = element_text(size=12,color="black", face= "bold",angle=45,hjust = 1),
        
        axis.text.y = element_text(size=12, color="black", face= "bold"),
        
        plot.title = element_text(size=12,color="black", face= "bold",hjust=0))+
  
  #geom_jitter(width = 0.2,show.legend =F,size=1.2) +
  scale_color_manual(values=c('#ECA8A9','#74AED4','#D3E2B7','#CFAFD4'))+
  
  labs(x="",y="",title="B-cells")+
  
  geom_signif(comparisons = list(c("viral", "noNIF"),
                                 
                                 c("viral", "fungus"),
                                 
                                 c("viral", "bacteria")),y_position=c(0.8,0.9,1.0),tip_length = 0,map_signif_level=TRUE)+
  
  ylim(0,1.3)+
  
  theme(strip.text.x = element_text(size = 12, colour = "black"))+
  
  theme(strip.background.x = element_rect(fill = "lightgrey")) 


ggplot(rna_cell_boxplot,aes(x=group, y=iDC,color=group))+ #scale_y_log10(limits = c(1, 100))+ 
  
  geom_boxplot(color = c('#ECA8A9','#74AED4','#D3E2B7','#CFAFD4'),size=1,width = 0.5,outlier.colour = NA) + theme_bw()+ 
  
  theme(panel.grid = element_blank(),
        
        panel.background = element_blank(),
        
        axis.line = element_line(),
        
        axis.text.x = element_text(size=12,color="black", face= "bold",angle=45,hjust = 1),
        
        axis.text.y = element_text(size=12, color="black", face= "bold"),
        
        plot.title = element_text(size=12,color="black", face= "bold",hjust=0))+
  
  #geom_jitter(width = 0.2,show.legend =F,size=1.2) +
  
  scale_color_manual(values=c('#ECA8A9','#74AED4','#D3E2B7','#CFAFD4'))+
  
  labs(x="",y="",title="DC")+
  geom_signif(comparisons = list(c("fungus", "noNIF"),
                                 
                                 c("viral", "fungus"),
                                 
                                 c("fungus", "bacteria")),y_position=c(0.8,0.9,1.0),tip_length = 0,map_signif_level=TRUE)+
  
  ylim(0,1.3)+
  theme(strip.text.x = element_text(size = 12, colour = "black"))+
  
  theme(strip.background.x = element_rect(fill = "lightgrey")) 


ggplot(rna_cell_boxplot,aes(x=group, y=Platelets,color=group))+ #scale_y_log10(limits = c(1, 100))+ 
  
  geom_boxplot(color = c('#ECA8A9','#74AED4','#D3E2B7','#CFAFD4'),size=1,width = 0.5,outlier.colour = NA) + theme_bw()+ 
  
  theme(panel.grid = element_blank(),
        
        panel.background = element_blank(),
        
        axis.line = element_line(),
        
        axis.text.x = element_text(size=12,color="black", face= "bold",angle=45,hjust = 1),
        
        axis.text.y = element_text(size=12, color="black", face= "bold"),
        
        plot.title = element_text(size=12,color="black", face= "bold",hjust=0))+
  
  #geom_jitter(width = 0.2,show.legend =F,size=1.2) +
  
  scale_color_manual(values=c('#ECA8A9','#74AED4','#D3E2B7','#CFAFD4'))+
  
  labs(x="",y="",title="Platelets")+
  
  geom_signif(comparisons = list(c("fungus", "noNIF"),
                                 
                                 c("viral", "noNIF"),
                                 
                                 c("noNIF", "bacteria")),y_position=c(0.02,0.03,0.04),tip_length = 0,map_signif_level=TRUE)+
  
  ylim(0,0.06)+
  
  theme(strip.text.x = element_text(size = 12, colour = "black"))+
  
  theme(strip.background.x = element_rect(fill = "lightgrey")) 


### RF based

library(randomForest)

fold_times<-40

true_test_lable<-c()

pre_ran_lable<-c()


for(f in 1:fold_times){
  
  print(f)
  
  #get random data
  sample(1:nrow(train_data), nrow(train_data)*0.1, replace = FALSE)->rdi
  
  train_data_f<-train_data[-rdi,]
  
  test_data_f<-train_data[rdi,]
  
  #get true lable
  true_test_lable<-c(true_test_lable,train_data$group[rdi])
  
  wine_randomforest <- randomForest(group ~ .,
                                    
                                    data = train_data_f,
                                    
                                    ntree =500,
                                    
                                    mtry=10,
                                    
                                    importance=TRUE ,
                                    
                                    proximity=TRUE)
  
  
  imp<-wine_randomforest$importance
  
  pre_ran <- predict(wine_randomforest,newdata=test_data_f)
  
  pre_ran_lable<-c(pre_ran_lable,pre_ran)
  
}

fold_roc<-roc(true_test_lable, as.numeric(pre_ran_lable), plot=TRUE, print.thres=TRUE, print.auc=TRUE)


#### combine models

lr_infected <- glm(true_label ~ rna_normalized+csf_result+blood_result, data = combine_results, family = binomial)

### 
## triangle
metadata_bvf <- metadata[c(bac_id,viral_id,fungus_id),]

results_score_norm_frame<-data.frame(id=rownames(metadata_bvf),label=metadata_bvf$group,
                                     
                                     score_b=results_score_b, score_v=results_score_v,
                                     
                                     score_f=results_score_f)

results_score_norm_frame$max_score <- NA

for (i in 1:nrow(results_score_norm_frame)){
  
  results_score_norm_frame$max_score[i] <- max(results_score_norm_frame[,c(3:5)])
}

results_score_norm_frame$max_score<-max_score/10

colnames(results_score_norm_frame)[3:5]<-c("Bacteria","Viral","Fungal")

## normalize ## ref: cut off for each score

##
results_score_norm_frame_n <- results_score_norm_frame

results_score_norm_frame_n$b <- NA

for (i in 1:nrow(results_score_norm_frame_n)){
  
  if(results_score_norm_frame_n$Bacteria[i] < -1){
    
    results_score_norm_frame_n$b[i] <- (results_score_norm_frame_n$Bacteria[i]+1)/6
  }else{
    results_score_norm_frame_n$b[i] <- (results_score_norm_frame_n$Bacteria[i]+1)/7
  }
  
}
results_score_norm_frame_n$b <- (results_score_norm_frame_n$b+1)/2

results_score_norm_frame_n$v <- NA
for (i in 1:nrow(results_score_norm_frame_n)){
  
  results_score_norm_frame_n$v[i] <- ((results_score_norm_frame_n$Viral[i]+6)/14)*2-1
  
}

results_score_norm_frame_n$v <- (results_score_norm_frame_n$v+1)/2


results_score_norm_frame_n$f <- NA

for (i in 1:nrow(results_score_norm_frame_n)){
  
  results_score_norm_frame_n$f[i] <- ((results_score_norm_frame_n$Fungal[i]+9)/16)*2-1
  
}

results_score_norm_frame_n$f <- (results_score_norm_frame_n$f+1)/2

max_score<-apply(results_score_norm_frame_n[,7:9],1,max)

results_score_norm_frame_n$max_score<-max_score

library(ggtern)
###

p1<-ggtern(data=results_score_norm_frame_n,aes(x=b,y=v,z=f))+
  
  geom_point(aes(size=max_score,color=label),alpha=0.8)

p1

#
p2<-p1+scale_colour_manual(values = c("#E41A1C","#377EB8","#984EA3"))

p2

#
p3<-p2+theme_minimal()+
  
  theme_legend_position(x = "topleft")
#p3

#
p4<-p2+theme_bw()+
  
  theme_legend_position(x = "tr")
p4

#
p5<-p2+theme_void()+
  
  theme_legend_position(x = "tr")
p5

#
p6 <- p2+theme_tropical()+
  theme_legend_position(x = "tr")+theme_custom(col.T = "#984EA3",
                                               col.L = "#E41A1C",
                                               col.R = "#377EB8",)
p6












