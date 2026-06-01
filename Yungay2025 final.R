library(vegan)
library(ape)
library(DESeq2)
library(reshape2)
library(data.table)
library(ggplot2)
library(pheatmap)
library(ggpubr)
library(ggsignif)
library(data.table)
library(grid)


setwd("C:/Users/Isabella/Documents/Yungay")

#cellcount
cellcount=read.csv("yungay dead_alive.csv")
cellcountyungay= cellcount[1:63,]

cellcountyungay= cellcountyungay[cellcountyungay$Classification!="Dead",]

cellcountyungay$countlog=log(cellcountyungay$Cells.count.g,base=10)

my_comparisons <- list(c("Top", "Bottom"))

#figure 1
figure1a <- ggplot(cellcountyungay, aes(x=Region, y=countlog, fill=Classification)) + 
  geom_boxplot() +
  theme_minimal() +
  stat_compare_means(comparisons = my_comparisons, label="p.signif") +
  xlab("Halite region") +
  ylab("Cell count [log10 (cells/gr)]") +
  ggtitle("A")
figure1a

cellcounttop = cellcount[cellcount$Region=="Top",]

cellcounttop$location = c(rep("Yungay",21),
                          rep("Llamara Wet",3),
                          rep("Llamara Intermediate",2),
                          rep("Llamara Dry",3))

cellcounttop$countlog=log(cellcounttop$Cells.count.g,base=10)
labels <- c("YG", "LlD", "LlI", "LlW")

my_comparisons2 <- list( c("Yungay", "Llamara Wet"))
figure1b = ggplot(cellcounttop,aes(x=location, y=countlog)) +
  geom_boxplot(fill="#F8766D") +
  theme_minimal() +
  stat_compare_means(comparisons = my_comparisons2, label = "p.signif") +
  scale_x_discrete(label = labels, limits = c("Yungay", "Llamara Dry", "Llamara Intermediate", "Llamara Wet")) +
  xlab("") +
  ylab("Cell count [log10 (cells/gr)]") +
  ggtitle("B")
figure1b


#figure4
yungay = read.csv("abundancetable_2.csv")
sample = read.csv("Samples_info.csv")

yungay_cnames = colnames(yungay)
yungay_rnames = yungay$Genomic.bins
yungay2 = transpose(yungay)

chars = yungay2[2:35,]
yungay3 = matrix(NA, nrow = length(chars[,1]), ncol = length(chars[1,]))
for(i in 1:length(chars))
{
  temp = as.numeric(as.character(chars[,i]))
  yungay3[,i] = temp
}
colnames(yungay3) = yungay_rnames
rownames(yungay3) = yungay_cnames[2:35]

yungay3_tax = as.data.frame(yungay3) 
yungay_beta = vegdist(yungay3_tax, method = "bray")
yungay_pcoa = pcoa(yungay_beta)

grouping = data.frame(rownames(yungay3_tax),
                      c(rep("Llamara Intermediate",3),
                        rep("Yungay Native",4),
                        rep("Llamara Intermediate",2),
                        rep("Llamara Wet",2),
                        rep("Yungay Transplant",3),
                        rep("Llamara Wet",3),
                        rep("Llamara Dry",6),
                        rep("Llamara Intermediate",2),
                        rep("Salar Grande",5),
                        rep("Yungay Native",1),
                        rep("Llamara Wet",3)))

colnames(grouping) = c("Samples", "Location")
a = anosim(yungay3_tax, grouping$Location, distance = "bray", permutations = 999)
pcoa_table_yungay = as.data.frame(cbind(yungay_pcoa$vectors[,1],
                                        yungay_pcoa$vectors[,2]))
pcoa_table_yungay$Location = c(rep("Llamara Intermediate",3),
                               rep("Yungay Native",4),
                               rep("Llamara Intermediate",2),
                               rep("Llamara Wet",2),
                               rep("Yungay Transplant",3),
                               rep("Llamara Wet",3),
                               rep("Llamara Dry",6),
                               rep("Llamara Intermediate",2),
                               rep("Salar Grande",5),
                               rep("Yungay Native",1),
                               rep("Llamara Wet",3))

pcoa_table_yungay2 = pcoa_table_yungay[- grep("Yungay Transplant", pcoa_table_yungay$Location),]
figure4 = ggplot(pcoa_table_yungay2,aes(x=V1,y=V2)) +
  geom_point(size=3,aes(fill=Location),pch=21,col="black") +
  theme_minimal() +
  xlab("PCOA1 (29.3%)") +
  ylab("PCOA2 (45.2%)") +
  annotate("text", x = 0.35, y = 0.4, label = "ANOSIM < 0.05")
figure4

yungaylocation = yungay3_tax
yungaylocation$Location = pcoa_table_yungay$Location

mean_by_loc_bins = aggregate(.~ Location, yungaylocation, function(x) c(mean = mean(x)))
rownames(mean_by_loc_bins) = c("LlD","LlI","LlW","SG","YG","YT")
mean_by_loc_bins = as.data.frame(t(mean_by_loc_bins[,-1])) 

mean_by_loc_bins2 = mean_by_loc_bins[,-6]

#figure3
figure3a = pheatmap(decostand(mean_by_loc_bins2,method="total",MARGIN=2),
                    show_rownames = F, 
                    fontsize_row = 4, 
                    cluster_cols = T, 
                    cluster_rows = T)
grid.text("Relative\nabundance[%]", x = 0.95, y = 0.95, 
          rot = 0, gp = gpar(fontsize = 12))
figure3a

mag21 = yungay[21,c(2:35)]
mag28 = yungay[28,c(2:35)]
otros = yungay[-c(21,28),]

otros2 = colSums(otros[,2:35])

yungayproporcion = rbind(mag21,mag28,otros2)
yungayproporcion = decostand(yungayproporcion,method="total",MARGIN = 2)

yungayproporcion$genomicmags = c("MAG 21", "MAG 28", "Others")

yungayproporcion = melt(yungayproporcion)
yungayproporcion["Lugar"] = c(rep("Llamara intermediate",9),rep("Yungay native",12),
                              rep("Llamara intermediate",6),rep("Llamara wet",6),
                              rep("Yungay transplant",9),rep("Llamara wet",9),
                              rep("Llamara dry",18),rep("Llamara intermediate",6),
                              rep("Salar Grande",15),rep("Yungay native",3),
                              rep("Llamara wet",9))



yungayproporcion$Lugar <- factor(yungayproporcion$Lugar , levels=c("Yungay native", "Llamara dry", "Llamara intermediate", "Llamara wet",
                                                                   "Yungay transplant", "Salar Grande"))
yungayproporcion2 = yungayproporcion[-c(34:42),]

labels2 <- c("YG", "LlD", "LlI", "LlW", "SG")
comparisons_list <- list(
  "MAG 21" = list(c("Yungay native", "Llamara dry"), c("Yungay native", "Llamara intermediate"),
                  c("Yungay native", "Llamara wet"), c("Yungay native", "Salar Grande")),
  "MAG 28" = list(c("Yungay native", "Llamara dry"), c("Yungay native", "Llamara intermediate"),
                  c("Yungay native", "Llamara wet"), c("Yungay native", "Salar Grande")),
  "Others"  = list(c("Yungay native", "Llamara dry"), c("Yungay native", "Llamara intermediate"),
                   c("Yungay native", "Llamara wet"), c("Yungay native", "Salar Grande"))
)


stat_layers <- lapply(names(comparisons_list), function(facet_name){
  
  data_facet <- subset(yungayproporcion2, genomicmags == facet_name)
  max_val <- max(data_facet$value, na.rm = TRUE)
  n_comp <- length(comparisons_list[[facet_name]])
  
  stat_compare_means(
    data = data_facet,
    aes(group = Lugar),
    hide.ns = TRUE,
    comparisons = comparisons_list[[facet_name]],
    label = "p.signif",
    y.position = seq(max_val*1.05, max_val*1.05 + 0.05*(n_comp-1), length.out = n_comp)
  )
})


figure3b <- ggplot(yungayproporcion2, aes(y=value, x=Lugar)) +
  geom_boxplot(fill="#F8766D") +
  geom_point(color="black", size=1, alpha=0.9) +
  facet_wrap(~genomicmags) +
  ylab("Relative abundance [%]") +
  xlab("") +
  scale_x_discrete(labels = labels2) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  stat_layers  # añadir todas las capas generadas

figure3b


#figure 6
bin19 = read.csv("bin19_ko.csv")
LlD6_7 = read.csv("LlD6_7_ko.csv")
LlI8_21 = read.csv("LlI8_21.csv")
LlW12_8 = read.csv("LlW12_8_ko.csv")
LlW12_9 = read.csv("LlW12_9_ko.csv")
LlW9_7 = read.csv("LlW9_7_ko.csv")
SG1_13 = read.csv("SG1_13_ko.csv")
SG5_40 = read.csv("SG5_40_ko.csv")


MAG_60 = unique(bin19$v5)
MAG_21= unique(LlD6_7$v5)
MAG_48 = unique(LlI8_21$v5)
MAG_28 = unique(LlW12_8$v5)
MAG_37 = unique(LlW12_9$v5)
MAG_2 = unique(LlW9_7$v5)
MAG_49 = unique(SG1_13$v5)
MAG_7 = unique(SG5_40$v5)

mags = c("MAG_60", "MAG_21","MAG_48","MAG_28","MAG_37","MAG_2","MAG_49","MAG_7")
mags_annotation = as.data.frame(t(splitstackshape:::charMat(listOfValues = mget(mags), fill = 0L))) ##presence absence from bin list
colnames(mags_annotation) = mags
mags_annotation$KO_ID = rownames(mags_annotation)
mags_annotation = mags_annotation[-1,]
osmogenes1 = read.csv("osmo_genes.csv")

osmo_mags = merge(osmogenes1, mags_annotation, by = "KO_ID")
rownames(osmo_mags) = osmo_mags$Gene.name

annotation_row_adapt = as.data.frame(osmo_mags[,c(3,4,5)])
rownames(annotation_row_adapt) = annotation_row_adapt$Gene.name

annotation_row_adapt$Adaptation <- factor(annotation_row_adapt$Adaptation, 
                                          levels = c("Compatible solute production", 
                                                     "Compatible solute transport", 
                                                     "Compatible solute usage", 
                                                     "Salt-in",
                                                     "Inorganic and gaseous energy sources"))


annotation_row_adapt <- annotation_row_adapt[order(annotation_row_adapt$Adaptation), , drop = FALSE]
osmo_mags <- osmo_mags[rownames(annotation_row_adapt), ]  

o1 = pheatmap(osmo_mags[,6:13], color = c("gray","red3"), cluster_rows = F,
              annotation_row = annotation_row_adapt[3],
              legend = F, fontsize = 12, border_color = "black")
o1

osmogenes2 = read.csv("osmo_genes NIxon.csv")
osmo_mags2 = merge(osmogenes2, mags_annotation, by = "KO_ID")
rownames(osmo_mags2) = osmo_mags2$Gene.name

annotation_row_adapt = as.data.frame(osmo_mags2[,c(2,3,4)])
rownames(annotation_row_adapt) = annotation_row_adapt$Gene.name

annotation_row_adapt$Adaptation <- factor(annotation_row_adapt$Adaptation, 
                                          levels = c("Compatible solute production", 
                                                     "Compatible solute transport", 
                                                     "Compatible solute usage", 
                                                     "Salt-in",
                                                     "Inorganic and gaseous energy sources"))


annotation_row_adapt <- annotation_row_adapt[order(annotation_row_adapt$Adaptation), , drop = FALSE]
osmo_mags2 <- osmo_mags2[rownames(annotation_row_adapt), ] 

o2 = pheatmap(osmo_mags2[,5:12], color = c("gray","red3"), cluster_rows = F,
              annotation_row = annotation_row_adapt[3],
              gaps_row = c(13,26,33,46),
              gaps_col = c(2),
              legend = F, fontsize = 10, border_color = "black")
o2

