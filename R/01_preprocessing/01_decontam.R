library(decontam)

wilcox_contam_test <- function(relab,neg,threshold){
  p.value <- apply(relab,1,function(x){return(wilcox.test(as.numeric(as.character(x[!neg])),
                                                          as.numeric(as.character(x[neg])),
                                                          alternative="less",exact=FALSE)$p.value)})
  fdr <- unlist(lapply(p.value,function(x){return(p.adjust(x, method="BH", n = length(p.value)))}))
  contam <- as.data.frame(cbind(p.value, fdr, ifelse(p.value<threshold, 'TRUE', 'FALSE')))
  rownames(contam) <- rownames(relab)
  colnames(contam) <- c("p.value","fdr","contaminant")
  return(contam)
}

identify_contam <- function(counts,relab,comparison.list){
  contam <- list()
  print(length(comparison.list))
  
  for(i in 1:length(comparison.list)){
    contam[[i]] <- list()
    
    counts.subset <- counts[,unlist(comparison.list[[i]])]
    relab.subset <- relab[,unlist(comparison.list[[i]])]
    libsizes <- colSums(counts.subset)
    bkg.samples <- c(rep(F,length(unlist(comparison.list[[i]][1]))),
                     rep(T,length(unlist(comparison.list[[i]][2]))))
    
    contam[[i]]$prev <- isContaminant(t(as.matrix(counts.subset)),
                                      method="prevalence",
                                      neg=bkg.samples,
                                      threshold=0.25)
    contam[[i]]$freq <- isContaminant(t(as.matrix(counts.subset)),
                                      method="frequency",
                                      neg=bkg.samples,
                                      conc=libsizes,
                                      threshold=0.25)
    contam[[i]]$combined <- isContaminant(t(as.matrix(counts.subset)),
                                          method="combined",
                                          neg=bkg.samples,
                                          conc=libsizes,
                                          threshold=0.25)
    contam[[i]]$wilcox <- wilcox_contam_test(relab.subset,
                                             neg=bkg.samples, threshold=0.05)
  }
  names(contam) <- names(comparison.list)
  return(contam)
}

# DECONTAM ==============================================================================
# adapted from pipeline from Matthew Chung
# Run decontam and Mann-Whitney decontam functions
contam <- list()
comparison.list <- list()

comparison.list$all_vs_water <- list(c(which(data2$SampleType == "positive"),
                                     which(data2$SampleType == "stool"),
                                     which(data2$SampleType == "control")),
                                   which(data2$SampleType == "water"))
comparison.list$stool_vs_water <- list(which(data2$SampleType == "stool"),
                                  which(data2$SampleType == "water"))
comparison.list$positive_vs_water <- list(which(data2$SampleType == "positive"),
                                  which(data2$SampleType == "water"))

use.rel.abund <- sweep(use, 2, colSums(use), `/`) * 100
nn <- intersect(rownames(data2), colnames(use.rel.abund)) #636
use.rel.abund <- use.rel.abund[,nn]
counts.airway.nofilt.636

contam <- identify_contam(counts.airway.nofilt.636,
                          use.rel.abund,
                          comparison.list)

## This is to create an empty matrix for all top medians ####
## I will manipulate this data frame
top.relab.medians <- as.data.frame(matrix(ncol=0,nrow=12922))

# Moving the rownames to top.relab.medians 
# going create two columns for medians to plot 
# This may not be necessary top.relab.medians <- NULL 
rownames(top.relab.medians) <- rownames(counts.airway.rel)
# sample_data(counts.airway.rel)
top.relab.medians$medians.BKG <- rowMedians(as.matrix(counts.airway.rel[, grepl("BKG", colnames(counts.airway.rel))]))
top.relab.medians$medians.LA <- rowMedians(as.matrix(counts.airway.rel[, grepl("Trach|BAL|Trio", colnames(counts.airway.rel))]))
top.relab.medians$medians.UA <- rowMedians(as.matrix(counts.airway.rel[, grepl("UA", colnames(counts.airway.rel))]))
head(top.relab.medians)

# checking what these are 
colnames(top.relab.medians)
rownames(top.relab.medians) 

# So we're gonna rank first and assign rank.order.bkg and rank.order.test
# rank.order.BKG
top.relab.medians <- top.relab.medians[order(top.relab.medians$medians.BKG, decreasing = TRUE), , drop = FALSE ]
top.relab.medians$rank.order.BKG <- 1:nrow(top.relab.medians)
top.relab.medians$rank.order.BKG.name <- paste0(rownames(top.relab.medians)," ","(",top.relab.medians$rank.order.BKG,")")

# rank.order.LA
top.relab.medians <- top.relab.medians[order(top.relab.medians$medians.LA, decreasing = TRUE), , drop = FALSE ]
top.relab.medians$rank.order.LA <- 1:nrow(top.relab.medians)
top.relab.medians$rank.order.LA.name <- paste0(rownames(top.relab.medians)," ","(",top.relab.medians$rank.order.LA,")")

# rank.order.UA
top.relab.medians <- top.relab.medians[order(top.relab.medians$medians.UA, decreasing = TRUE), , drop = FALSE ]
top.relab.medians$rank.order.UA <- 1:nrow(top.relab.medians)
top.relab.medians$rank.order.UA.name <- paste0(rownames(top.relab.medians)," ","(",top.relab.medians$rank.order.UA,")")
head(top.relab.medians)

# double checking the medians / values 
str(top.relab.medians)
head(top.relab.medians)

# Re-rank based upon the background/LA/UA decreasing from highest to lowest ==============
top.relab.medians <- top.relab.medians[order(top.relab.medians$rank.order.BKG, decreasing = FALSE), , drop = FALSE ]
head(top.relab.medians)

top.relab.medians <- top.relab.medians[order(top.relab.medians$rank.order.LA, decreasing = FALSE), , drop = FALSE ]
top.relab.medians <- top.relab.medians[order(top.relab.medians$rank.order.UA, decreasing = FALSE), , drop = FALSE ]

# Taking the top hundred based upon background sort 
# This should be the last sort based upon medians.bal.bpt
top.2 <- top.relab.medians
top.3 <- head(top.2, 100)

# double checking the medians / values 
rownames(top.3)
head(top.3)

# Filtering ONLY the top 100 taxa for background (we can do this for whatever we want)
# The problem is just ordering it based upon rank 
counts.airway.rel.top <- counts.airway.rel %>% 
  dplyr::filter(rownames(counts.airway.rel) %in% rownames(top.3))

# Re ordered and saved into a new group (previously filtered)
# relab.subset.top.match now have only 100 taxa ordered by top background 
counts.airway.rel.top.match <- counts.airway.rel.top[match(rownames(top.3),rownames(counts.airway.rel.top)),]

# relab.subset.top.match should = top.3 
# should NOT match relab.subset.top (this is just the filter step) 
# you can check below 
# NOT matched
head(rownames(counts.airway.rel.top))
# MATCH 
head(rownames(counts.airway.rel.top.match))
head(rownames(top.3))
colnames(top.3)
colnames(counts.airway.rel.top.match)

# Adding contam data (saved to the end to add)
# This was run lower down so if you get here and it doesn't run will need to go back 
# contam[[1]]$combined$contaminant
# contam[[1]]$prev$contaminant
# top.relab.medians$contaminant <- contam[[1]]$combined$contaminant[match(rownames(top.relab.medians), rownames(contam[[1]]$combined))]
# top.relab.medians$contaminant <- contam[[1]]$prev$contaminant[match(rownames(top.relab.medians), rownames(contam[[1]]$prev))]
top.relab.medians$contaminant <- contam[[1]]$freq$contaminant[match(rownames(top.relab.medians), rownames(contam[[1]]$freq))]
table(top.relab.medians$contaminant) #FALSE 5613 TRUE 7309 
head(top.relab.medians)
# write.csv(top.relab.medians, "decontam_freq_0.10.csv")

# Taking the top hundred based upon background sort 
# This should be the last sort based upon medians.bal.bpt
top.2 <- top.relab.medians
top.3 <- head(top.2, 100)

# double checking the medians / values 
rownames(top.3)
head(top.3)

# Transposition of the figure, maybe at this point replace the column names 
# The previous edit should have removed all character columns 
counts.airway.rel.top.match.transpose <- as.data.frame(t(counts.airway.rel.top.match))

# Checking the status of the transposted data frame 
# str() for all taxa should be numeric (if it isn't need to change, revisit transposition)
rownames(counts.airway.rel.top.match.transpose)
colnames(counts.airway.rel.top.match.transpose)
str(counts.airway.rel.top.match.transpose)

# name a new column with categories 
counts.airway.rel.top.match.transpose$category <- rownames(counts.airway.rel.top.match.transpose)

# rename variables within the new column
counts.airway.rel.top.match.transpose$category[grepl("BKG",counts.airway.rel.top.match.transpose$category)] <- "BKG"
counts.airway.rel.top.match.transpose$category[grepl("Trach|BAL|Trio",counts.airway.rel.top.match.transpose$category)] <- "LA"
counts.airway.rel.top.match.transpose$category[grepl("UA",counts.airway.rel.top.match.transpose$category)] <- "UA"

# Checking of this is all correct, 
counts.airway.rel.top.match.transpose$category
rownames(counts.airway.rel.top.match.transpose)
str(counts.airway.rel.top.match.transpose)
dim(counts.airway.rel.top.match.transpose)

# Reverse column order 
counts.airway.rel.top.match.transpose.reverse <- counts.airway.rel.top.match.transpose[,order(ncol(counts.airway.rel.top.match.transpose):1)]

# Subset based on comparisons 
counts.airway.rel.top.match.transpose.reverse.BKG <- subset(counts.airway.rel.top.match.transpose.reverse, category == c("BKG"))
counts.airway.rel.top.match.transpose.reverse.LA <- subset(counts.airway.rel.top.match.transpose.reverse, category == c("LA"))
counts.airway.rel.top.match.transpose.reverse.UA <- subset(counts.airway.rel.top.match.transpose.reverse, category == c("UA"))

# Change colnames for BKG 
counts.airway.rel.top.match.transpose.reverse.BKG <- subset(counts.airway.rel.top.match.transpose.reverse.BKG, select=-c(category))
colnames(counts.airway.rel.top.match.transpose.reverse.BKG) <- rev(top.3$rank.order.BKG.name)
top.3$color <- ifelse(top.3$contaminant, "red", "black")

p2 <- counts.airway.rel.top.match.transpose.reverse.BKG %>% dplyr::select(everything()) %>% tidyr::gather("id", "value",1:100, factor_key = TRUE) %>%
  ggplot(., aes(x=id, y=value)) + 
  geom_boxplot(color="#545454", fill="#7F7F7F", alpha=0.2) + 
  coord_flip() +
  #  scale_x_discrete(limits = unique(colnames("id"))) +
  # geom_dotplot(binaxis='y', stackdir='center', dotsize=0.15) + 
  ylim(0,10) + xlab("") + ylab("Relative Abundance (%)") +
  theme_bw() + 
  theme(axis.text.y=element_text(size = 12, color=rev(top.3$color)), axis.title.x = element_text(margin=margin(t=3)))
# theme(axis.text.x=element_text(angle=90,hjust=1))

# Change colnames for LA 
counts.airway.rel.top.match.transpose.reverse.LA <- subset(counts.airway.rel.top.match.transpose.reverse.LA, select=-c(category))
colnames(counts.airway.rel.top.match.transpose.reverse.LA) <- rev(top.3$rank.order.LA.name)
top.3$color <- ifelse(top.3$contaminant, "red", "black")

p3 <- counts.airway.rel.top.match.transpose.reverse.LA %>% dplyr::select(everything()) %>% tidyr::gather("id", "value",1:100, factor_key = TRUE) %>%
  ggplot(., aes(x=id, y=value)) + 
  geom_boxplot(color="#EEB422", fill="#FFC125", alpha=0.2) + 
  coord_flip() +
  #  scale_x_discrete(limits = unique(colnames("id"))) +
  # geom_dotplot(binaxis='y', stackdir='center', dotsize=0.15) + 
  ylim(0,10) +  ylab("Relative Abundance (%)") + xlab("") +
  theme_bw() + 
  theme(axis.text.y=element_text(size = 12, color=rev(top.3$color)), axis.title.x = element_text(margin=margin(t=3)))
# theme(axis.text.x=element_text(angle=90,hjust=1))

# Change colnames for UA 
counts.airway.rel.top.match.transpose.reverse.UA <- subset(counts.airway.rel.top.match.transpose.reverse.UA, select=-c(category))
colnames(counts.airway.rel.top.match.transpose.reverse.UA) <- rev(top.3$rank.order.UA.name)
top.3$color <- ifelse(top.3$contaminant, "red", "black")

p4 <- counts.airway.rel.top.match.transpose.reverse.UA %>% tidyr::gather("id", "value",1:100, factor_key = TRUE) %>%
  ggplot(., aes(x=id, y=value)) + 
  geom_boxplot(color="#8968CD", fill="#AB82FF", alpha=0.2) + 
  coord_flip() +
  #  scale_x_discrete(limits = unique(colnames("id"))) +
  # geom_dotplot(binaxis='y', stackdir='center', dotsize=0.15) +
  ylim(0,10) + ylab("Relative Abundance (%)") + xlab("") +
  theme_bw() +
  theme(axis.text.y=element_text(size = 12, color=rev(top.3$color)), axis.title.x = element_text(margin=margin(t=3)))
# theme(axis.text.x=element_text(angle=90,hjust=1))

## decontam plot ####
# plot_contam_plot
plot.df.all <- as.data.frame(rbind(cbind("Mann-Whitney U test",rownames(contam[[1]]$wilcox)[contam[[1]]$wilcox$contaminant == T]),
                                   cbind("decontam prevalence",rownames(contam[[1]]$prev)[contam[[1]]$prev$contaminant == T]),
                                   cbind("decontam frequency",rownames(contam[[1]]$freq)[contam[[1]]$freq$contaminant == T]),
                                   cbind("decontam combined",rownames(contam[[1]]$combined)[contam[[1]]$combined$contaminant == T])))
plot.df.all <- plot.df.all[plot.df.all[,2] %in% rownames(top.3),]

head(plot.df.all)
table(contam[1]$All_vs_BKG$combined$contaminant == T) # False 3508 True 9414

plot.df.all[,1] <- factor(plot.df.all[,1],levels=c("Mann-Whitney U test","decontam prevalence","decontam frequency","decontam combined"))
plot.df.all[,2] <- factor(plot.df.all[,2],levels=rev(rownames(top.3)))
plot1 <- ggplot()+
  geom_point(mapping=aes(x=!!plot.df.all[,1],y=!!plot.df.all[,2],color=!!plot.df.all[,1]),size=2)+
  guides(color = "none")+
  theme_bw()+  
  scale_color_discrete(drop=FALSE) +
  scale_x_discrete(drop = FALSE)+
  scale_y_discrete(drop = FALSE)+
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1))

## GGARRANGE ALL PLOTS ####
plot.all <- ggarrange(plot1, p2, p3, p4, ncol=2, nrow=2, labels="AUTO")
pdf(file="decontam_mc_LA,UA,BKG_combination.threshold.0.50.pdf", width=20, height=20)
plot.all
dev.off()

plot.all <- ggarrange(p2, p3, p4, ncol=3, nrow=1, widths = c(0.3, 0.35, 0.35), labels="AUTO")
pdf(file="decontam_mc_LA,UA,BKG_comb.threshold.0.10_10.pdf", width=22, height=18)
plot.all
dev.off()


wilcox_contam_test <- function(relab,neg,threshold){
  p.value <- apply(relab,1,function(x){return(wilcox.test(as.numeric(as.character(x[!neg])),
                                                          as.numeric(as.character(x[neg])),
                                                          alternative="less",exact=FALSE)$p.value)})
  fdr <- unlist(lapply(p.value,function(x){return(p.adjust(x, method="BH", n = length(p.value)))}))
  contam <- as.data.frame(cbind(p.value, fdr, ifelse(p.value<threshold, 'TRUE', 'FALSE')))
  rownames(contam) <- rownames(relab)
  colnames(contam) <- c("p.value","fdr","contaminant")
  return(contam)
}

identify_contam <- function(counts,relab,comparison.list){
  contam <- list()
  print(length(comparison.list))
  
  for(i in 1:length(comparison.list)){
    contam[[i]] <- list()
    
    counts.subset <- counts[,unlist(comparison.list[[i]])]
    relab.subset <- relab[,unlist(comparison.list[[i]])]
    libsizes <- colSums(counts.subset)
    bkg.samples <- c(rep(F,length(unlist(comparison.list[[i]][1]))),
                     rep(T,length(unlist(comparison.list[[i]][2]))))
    
    contam[[i]]$prev <- isContaminant(t(as.matrix(counts.subset)),
                                      method="prevalence",
                                      neg=bkg.samples,
                                      threshold=0.10)
    contam[[i]]$freq <- isContaminant(t(as.matrix(counts.subset)),
                                      method="frequency",
                                      neg=bkg.samples,
                                      conc=libsizes,
                                      threshold=0.10)
    contam[[i]]$combined <- isContaminant(t(as.matrix(counts.subset)),
                                          method="combined",
                                          neg=bkg.samples,
                                          conc=libsizes,
                                          threshold=0.10)
    contam[[i]]$wilcox <- wilcox_contam_test(relab.subset,
                                             neg=bkg.samples, threshold=0.05)
  }
  names(contam) <- names(comparison.list)
  return(contam)
}
