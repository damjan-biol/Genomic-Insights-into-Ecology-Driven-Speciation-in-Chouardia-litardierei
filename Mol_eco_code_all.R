#stacks settings

ref_map.pl -S -T 32 --samples ~/storage3/SCILLA/scilla_bam_files/ 
-O ~/storage3/SCILLA/SL01SL02_POPMAP.txt 
-o ~/storage3/SCILLA/stacks/stacks_scilla_1_9_2023/ 
-X "pstacks:-m 4" -X "cstacks:-n 4" -b 3 -X "populations: --vcf -p 45 
--max_obs_het 0.70 -r 0.75 --write_single_snp --min_maf 0.01 -m 4 --structure 
--ordered_export --genepop 

#MAF and LD filtering
library(R.SamBada)
library(dartR)

prepareGeno("snps.vcf", 
            interactiveChecks = TRUE, 
            outputFile = "snps_filtered.csv", 
            saveGDS = TRUE, 
            mafThresh = 0.01, 
            ldThresh = 0.2, 
            directory = "Sambada/sambada/binaries/") 


#missingness filtering
snps <- vcfR::read.vcfR("snps.vcf", 
                        convertNA  = TRUE) 

snps_num <- vcfR::extract.gt(snps, 
                             element = "GT", 
                             IDtoRowNames  = F, 
                             as.numeric = F, 
                             convertNA = T,
                             return.alleles = F) 

snps_num_t <- t(snps_num)

snps_num_df <- data.frame(snps_num_t)

find_NAs <- function(x){
  NAs_TF <- is.na(x) 
  i_NA <- which(NAs_TF == TRUE) 
  N_NA <- length(i_NA) 
  
  cat("Results:",N_NA, "NAs present\n.") 
  return(i_NA) 
}

N_rows <- nrow(snps_num_df)

N_NA   <- rep(x = 0, times = N_rows) 
N_SNPs <- ncol(snps_num_df)

for(i in 1:N_rows){
  i_NA <- find_NAs(snps_num_df[i,]) 
  N_NA_i <- length(i_NA)
  N_NA[i] <- N_NA_i
}


percent_NA <- N_NA/N_SNPs*100 

i_NA_50percent <- which(percent_NA > 50) 
i_NA_50percent  

percent_NA_df <- as.data.frame(percent_NA)
row.names(percent_NA_df) <- row.names(snps_num_df)
write.xlsx(percent_NA_df,"snps_percent_NA.xlsx", rowNames = TRUE, keepNA = TRUE)


snps_cleaned_genlight <- gl.read.vcf("snps.vcf")
inds_to_drop <- snps_cleaned_genlight@ind
snps_cleaned_genlight <- gl.drop.ind(snps_cleaned_genlight, inds_to_drop)
snps_cleaned_genlight <- gl.compliance.check(snps_cleaned_genlight)
snps_cleaned_genlight 

chr_names <- snps_cleaned_genlight@chromosome

chr_names_correct <- paste0("contig", chr_names) 
chr_names_correct_factor <- as.factor(chr_names_correct) 

snps_cleaned_genlight@other$loc.metrics$position <- snps_cleaned_genlight@position
snps_cleaned_genlight@other$loc.metrics$chromosome <- chr_names_correct_factor
snps_cleaned_genlight@chromosome <- chr_names_correct_factor

gl2vcf(snps_cleaned_genlight, 
       outfile = "snps_cleaned_filtered", 
       outpath = getwd(), 
       snp_pos='position', 
       snp_chr = 'chromosome' 
)


##PCA
library(dartR)
library(plotly)

snps_cleaned_genlight <- gl.read.vcf("SNPs_m4_vcf_AD_cleaned_filtered_MAF_LD.vcf")
snps_cleaned_genlight <- gl.compliance.check(snps_cleaned_genlight) 

snps_cleaned_genlight
pop(snps_cleaned_genlight)

eco_names <- c("krška polja"  ,  "krška polja" ,   "krška polja"  ,   "krška polja" ,  
                 "krška polja"  ,
               "krška polja"  ,  "krška polja" ,   "krška polja" ,   "krška polja"   ,
               "krška polja"   ,  "krška polja"  ,  "krška polja" ,   "krška polja" ,  "krška polja"   ,
               "krška polja"  ,  "krška polja" ,   "krška polja"  ,  "krška polja"    ,
               "krška polja"  ,  "krška polja" ,   "krška polja"   ,  "krška polja"   ,
               "krška polja"  ,  "krška polja"  ,   "krška polja"  ,  "krška polja"   ,
               "krška polja"  ,  "krška polja" ,   "krška polja"  ,  "krška polja"   ,
               "krška polja"  ,  "krška polja" ,   "krška polja"  ,  "krška polja"   ,
               "krška polja"   ,  "krška polja"  ,   "krška polja"   ,  "krška polja"   ,
               "krška polja"   ,  "krška polja"  ,   "krška polja" ,  "krška polja"  ,
               "krška polja"  ,  "krška polja"  , "krška polja" ,  "krška polja"   ,
               "krška polja"  ,  "kamen, suho"   , "kamen, suho"  ,  "kamen, suho"   ,
               "kamen, suho"  ,  "krška polja"   , "krška polja"  ,  "krška polja"   ,
               "krška polja"  ,  "krška polja"   , "krška polja"  ,  "krška polja"   ,
               "krška polja"  ,  "krška polja"   , "krška polja"  ,  "krška polja"   ,
               "krška polja"  ,  "krška polja"  , "krška polja"  ,  "krška polja"   ,
               "krška polja"  ,  "krška polja"   , "krška polja"  ,  "krška polja"   ,
               "krška polja"  ,  "krška polja"   , "krška polja"  ,  "krška polja"   ,
               "krška polja"  ,  "krška polja"   , "krška polja"  ,  "krška polja"   ,
               "krška polja"  ,  "krška polja"   , "krška polja"  ,  "krška polja"   ,
               "krška polja"  ,  "krška polja"   , "krška polja"  ,  "krška polja"   ,
               "krška polja"  ,  "krška polja"   , "krška polja"  ,  "krška polja"   ,
               "krška polja"  ,  "krška polja"   , "krška polja"  ,  "krška polja"   ,
               "krška polja"  ,  "krška polja"   , "krška polja"  ,  "krška polja"   ,
               "krška polja"  ,  "krška polja"   , "krška polja"  ,  "krška polja"   ,
               "kamen, suho"  ,  
               "kamen, suho" ,  "kamen, suho"  , "kamen, suho"  ,  "kamen, suho"  ,
               "kamen, suho"  ,  "kamen, suho"   , "kamen, suho"  ,  "kamen, suho"   ,
               "kamen, suho"  ,  "kamen, suho"  , "kamen, suho"  ,  "kamen, suho"   ,
               "kamen, suho"  ,  "kamen, suho"   , "kamen, suho"  ,  "kamen, suho"   ,
               "kamen, suho"  ,  "kamen, suho"   , "kamen, suho"  ,  "kamen, suho"   ,
               "kamen, suho"  ,  "kamen, suho"   , "kamen, suho"  ,  "kamen, suho"   ,
               "kamen, suho"  )

eco_names_factor <- factor(eco_names)
print(eco_names_factor) 

snps_cleaned_genlight@other$eco <- eco_names_factor   
snps_cleaned_genlight 

pop_names <- c("21"  ,  "21" ,   "21"  ,   "21" ,  
               "20"  ,
               "20"  ,  "20" ,   "7" ,   "7"   ,
               "7"   ,  "7"  ,  "56" ,   "56" ,  "56"   ,
               "50"  ,  "50" ,   "50"  ,  "50"    ,
               "8"  ,  "8" ,   "8"   ,  "8"   ,
               "9"  ,  "9"  ,   "9"  ,  "9"   ,
               "11"  ,  "11" ,   "11"  ,  "11"   ,
               "42"  ,  "42" ,   "42"  ,  "44"   ,
               "44"   ,  "44"  ,   "44"   ,  "14"   ,
               "14"   ,  "14"  ,   "29" ,  "29"  ,
               "29"  ,  "46"  , "46" ,  "46"   ,
               "46"  ,  "16"   , "16"  ,  "16"   ,
               "16"  ,  "49"   , "49"  ,  "49"   ,
               "49"  ,  "15"   , "15"  ,  "15"   ,
               "15"  ,  "28"   , "28"  ,  "28"   ,
               "28"  ,  "24"  , "24"  ,  "24"   ,
               "24"  ,  "27"   , "27"  ,  "27"   ,
               "27"  ,  "30"   , "30"  ,  "30"   ,
               "30"  ,  "36"   , "36"  ,  "36"   ,
               "36"  ,  "37"   , "37"  ,  "37"   ,
               "38"  ,  "38"   , "38"  ,  "38"   ,
               "39"  ,  "39"   , "39"  ,  "39"   ,
               "43"  ,  "43"   , "43"  ,  "43"   ,
               "45"  ,  "45"   , "45"  ,  "45"   ,
               "52"  ,  "52"   , "52"  ,  "52"   ,
               "58"  ,  
               "58" ,  "58"  , "17"  ,  "17"  ,
               "17"  ,  "17"   , "22"  ,  "22"   ,
               "22"  ,  "22"  , "23"  ,  "23"   ,
               "23"  ,  "23"   , "23"  ,  "32"   ,
               "32"  ,  "32"   , "32"  ,  "32"   ,
               "48"  ,  "48"   , "48"  ,  "48"   ,
               "48"  )

pop_names_factor <- factor(pop_names)
print(pop_names_factor) 

snps_cleaned_genlight@pop <- pop_names_factor  


x.snps_cleaned_genlight_final <- tab(snps_cleaned_genlight, freq=TRUE, NA.method="mean")


prin_comp <- prcomp(x.snps_cleaned_genlight_final, rank. = 3) 
summary(prin_comp)

components <- prin_comp[["x"]]
components <- data.frame(components)
components$PC2 <- -components$PC2
components$PC3 <- -components$PC3
components = cbind(components, eco_names) 

tit_PC1_PC2_PC3 = 'Total Explained Variance = 49.80'


fig_eco_PC1_PC2_PC3 <- plot_ly(components, x = ~PC1, y = ~PC2, z = ~PC3,
                               color = ~eco_names, 
                               colors = c('tomato','#636EFA') ) %>%
  add_markers(size = 12)

fig_eco_PC1_PC2_PC3 <- fig_eco_PC1_PC2_PC3 %>%
  layout(
    title = tit_PC1_PC2_PC3, 
    scene = list(bgcolor = "#e5ecf6")) 

fig_eco_PC1_PC2_PC3 


tit_PC1_PC2 = 'Total Explained Variance = 46.77'

fig_eco_PC1_PC2 <- plot_ly(components, x = ~PC1, y = ~PC2, color = ~eco_names, colors = c('tomato','#636EFA') ) %>%
  add_markers(size = 12)

fig_eco_PC1_PC2 <- fig_eco_PC1_PC2 %>%
  layout(
    title = tit_PC1_PC2,
    scene = list(bgcolor = "#e5ecf6"))

fig_eco_PC1_PC2


##kmeans clustering
library(factoextra)
library(FactoMineR)

x.snps_cleaned_genlight_final_df <- as.data.frame(x.snps_cleaned_genlight_final)

res.hcpc <- HCPC(x.snps_cleaned_genlight_final_df, iter.max = 100, graph = FALSE)

fviz_dend(res.hcpc, 
          cex = 0.3,   lwd = 0.1,                  
          palette = "jco",               
          rect = TRUE, rect_fill = TRUE, 
          rect_border = "jco",           
          labels_track_height = 10    
)


my_kmeans <- kmeans(x.snps_cleaned_genlight_final_df,
                    nstart = 25,
                    centers = 3)

fviz_pca_ind(prin_comp,
             habillage = my_kmeans$cluster,
             label = "none",
             addEllipses = T)


##Nei phylogenetic tree
library(vcfR)
library(stats)
library(ade4)
library(ape)
library(adegenet)
library(phangorn)
library(hierfstat)
library(poppr)
library(openxlsx)

snps_vcfR <- vcfR::read.vcfR("snps_filtered_MAF_LD.vcf",
                        convertNA  = TRUE) 

snps_genind <- vcfR2genind(snps_vcfR, 
                           sep = "[/]", 
                           return.alleles = FALSE) 

snps_genind 
is.genind(snps_genind)
pop(snps_genind) 

pop_names <- c("21"  ,  "21" ,   "21"  ,   "21" ,  
               "20"  ,
               "20"  ,  "20" ,   "7" ,   "7"   ,
               "7"   ,  "7"  ,  "56" ,   "56" ,  "56"   ,
               "50"  ,  "50" ,   "50"  ,  "50"    ,
               "8"  ,  "8" ,   "8"   ,  "8"   ,
               "9"  ,  "9"  ,   "9"  ,  "9"   ,
               "11"  ,  "11" ,   "11"  ,  "11"   ,
               "42"  ,  "42" ,   "42"  ,  "44"   ,
               "44"   ,  "44"  ,   "44"   ,  "14"   ,
               "14"   ,  "14"  ,   "29" ,  "29"  ,
               "29"  ,  "46"  , "46" ,  "46"   ,
               "46"  ,  "16"   , "16"  ,  "16"   ,
               "16"  ,  "49"   , "49"  ,  "49"   ,
               "49"  ,  "15"   , "15"  ,  "15"   ,
               "15"  ,  "28"   , "28"  ,  "28"   ,
               "28"  ,  "24"  , "24"  ,  "24"   ,
               "24"  ,  "27"   , "27"  ,  "27"   ,
               "27"  ,  "30"   , "30"  ,  "30"   ,
               "30"  ,  "36"   , "36"  ,  "36"   ,
               "36"  ,  "37"   , "37"  ,  "37"   ,
               "38"  ,  "38"   , "38"  ,  "38"   ,
               "39"  ,  "39"   , "39"  ,  "39"   ,
               "43"  ,  "43"   , "43"  ,  "43"   ,
               "45"  ,  "45"   , "45"  ,  "45"   ,
               "52"  ,  "52"   , "52"  ,  "52"   ,
               "58"  ,  
               "58" ,  "58"  , "17"  ,  "17"  ,
               "17"  ,  "17"   , "22"  ,  "22"   ,
               "22"  ,  "22"  , "23"  ,  "23"   ,
               "23"  ,  "23"   , "23"  ,  "32"   ,
               "32"  ,  "32"   , "32"  ,  "32"   ,
               "48"  ,  "48"   , "48"  ,  "48"   ,
               "48"  )

pop_names_factor <- factor(pop_names$pop)

pop_names_factor <- factor(pop_names)
print(pop_names_factor) 

snps_genind@pop <- pop_names_factor  

snps_cleaned_genpop <- genind2genpop(snps_genind,
                                     pop = NULL)     
snps_cleaned_genpop                
snps_cleaned_genpop@tab[1:10,1:20] 

D_Nei_genpop <- dist.genpop(snps_cleaned_genpop, 
                        method = 1)             
class(D_Nei_genpop)   
length(D_Nei_genpop)  

tree_NJ_genpop_boots <- aboot(snps_cleaned_genpop, 
                     strata = NULL, 
                     tree = "nj", 
                     distance = "nei.dist", 
                     sample = 1000, 
                     cutoff = 50, 
                     showtree = TRUE, 
                     missing = "zero", 
                     mcutoff = 0,  
                     quiet = FALSE, 
                     root = FALSE) 

tree_NJ_genpop_boots_ladder <- ladderize(tree_NJ_genpop_boots)
plot(tree_NJ_genpop_boots_ladder, show.tip=TRUE, cex=.6, show.node.label=TRUE)

write.tree(phy=tree_NJ_genpop_boots_ladder,
           file="tree_NJ_genpop_boots.nwk")

write.nexus.dist(D_Nei_genpop, 
                 file = "gen_dist_populacije_Nei_splitstree.nex",
                 append = FALSE, 
                 upper = FALSE, 
                 diag = TRUE, 
                 digits = getOption("digits"), 
                 taxa = TRUE) 

##AMOVA
library(adegenet)
library(vcfR) 
library(poppr)

snps_vcfR <- vcfR::read.vcfR("SNPs_m4_vcf_AD_cleaned_filtered_MAF_LD.vcf", 
                             convertNA  = TRUE)  

snps_genind <- vcfR2genind(snps_vcfR, 
                           sep = "[/]",
                           return.alleles = FALSE)

snps_genind 
is.genind(snps_genind)
pop(snps_genind) 

pop_names <- c("21"  ,  "21" ,   "21"  ,   "21" ,  
               "20"  ,
               "20"  ,  "20" ,   "7" ,   "7"   ,
               "7"   ,  "7"  ,  "56" ,   "56" ,  "56"   ,
               "50"  ,  "50" ,   "50"  ,  "50"    ,
               "8"  ,  "8" ,   "8"   ,  "8"   ,
               "9"  ,  "9"  ,   "9"  ,  "9"   ,
               "11"  ,  "11" ,   "11"  ,  "11"   ,
               "42"  ,  "42" ,   "42"  ,  "44"   ,
               "44"   ,  "44"  ,   "44"   ,  "14"   ,
               "14"   ,  "14"  ,   "29" ,  "29"  ,
               "29"  ,  "46"  , "46" ,  "46"   ,
               "46"  ,  "16"   , "16"  ,  "16"   ,
               "16"  ,  "49"   , "49"  ,  "49"   ,
               "49"  ,  "15"   , "15"  ,  "15"   ,
               "15"  ,  "28"   , "28"  ,  "28"   ,
               "28"  ,  "24"  , "24"  ,  "24"   ,
               "24"  ,  "27"   , "27"  ,  "27"   ,
               "27"  ,  "30"   , "30"  ,  "30"   ,
               "30"  ,  "36"   , "36"  ,  "36"   ,
               "36"  ,  "37"   , "37"  ,  "37"   ,
               "38"  ,  "38"   , "38"  ,  "38"   ,
               "39"  ,  "39"   , "39"  ,  "39"   ,
               "43"  ,  "43"   , "43"  ,  "43"   ,
               "45"  ,  "45"   , "45"  ,  "45"   ,
               "52"  ,  "52"   , "52"  ,  "52"   ,
               "58"  ,  
               "58" ,  "58"  , "17"  ,  "17"  ,
               "17"  ,  "17"   , "22"  ,  "22"   ,
               "22"  ,  "22"  , "23"  ,  "23"   ,
               "23"  ,  "23"   , "23"  ,  "32"   ,
               "32"  ,  "32"   , "32"  ,  "32"   ,
               "48"  ,  "48"   , "48"  ,  "48"   ,
               "48"  )

pop_names_factor <- factor(pop_names$pop)

pop_names_factor <- factor(pop_names)
print(pop_names_factor) 

snps_genind@pop <- pop_names_factor 


ind_names <- head(indNames(snps_genind),128)
ind_names #izlista imena uzoraka

hierarchy_df <- as.data.frame(ind_names)

colnames(hierarchy_df) <- c("ind")

pop <- as.character(pop_names)
hierarchy_df$pop <- pop

strata(snps_genind) = hierarchy_df[-1] 
snps_genind                            
snps_genind@strata                     

snps_cleaned_genclone <- as.genclone(snps_genind)
snps_cleaned_genclone

snps_amova_pop <- poppr.amova(snps_cleaned_genclone, 
                          ~pop/pop, 
                          cutoff=0.5) 
snps_amova_pop 

write.csv2(snps_amova_pop$results, file = "snps_cleaned_AMOVA_pop_results.csv")
write.csv2(snps_amova_pop$componentsofcovariance, file = "snps_cleaned_AMOVA_pop_components_of_covariance.csv")
write.csv2(snps_amova_pop$statphi, file = "snps_cleaned_AMOVA_pop_statphi.csv")

snps_amova_pop_signif <- randtest(snps_amova_pop, nrepet = 999)
snps_amova_pop_signif
write.csv2(snps_amova_pop_signif$expvar, file = "snps_cleaned_AMOVA_pop_randtest.csv")


##Geographic distance
library(geosphere)
library(openxlsx)

koordinate <- read.xlsx("koordinate.xlsx", rowNames = T) 
koordinate <- as.data.frame(koordinate) 

koordinate$Longitude <- as.numeric(koordinate$Longitude)
koordinate$Latitude <- as.numeric(koordinate$Latitude)

dist_geo_matrix <- distm(koordinate, 
                         fun=distGeo) 

rownames(dist_geo_matrix) <- rownames(koordinate)
colnames(dist_geo_matrix) <- rownames(koordinate)

write.csv2(dist_geo_matrix, file = "geographic_distance_matrix.csv")


##Environmental distance
library(openxlsx)
env_podloga <- read.xlsx("env_tlo_IBD.xlsx", colNames = T, rowNames = T)

podloga_dist=dist(env_podloga$tlo)
podloga_dist=as.matrix(podloga_dist)

colnames(podloga_dist)=rownames(env_podloga)
rownames(podloga_dist)=rownames(env_podloga)

write.csv2(podloga_dist, "IBD_tlo_distance_matrix.csv")


##Fst
library(dartR)
library(openxlsx)

snps_cleaned_genlight <- gl.read.vcf("SNPs_m4_vcf_AD_cleaned_filtered_MAF_LD.vcf")
snps_cleaned_genlight <- gl.compliance.check(snps_cleaned_genlight)

snps_cleaned_genlight 
pop(snps_cleaned_genlight)

pop_names <- c("21"  ,  "21" ,   "21"  ,   "21" ,  
               "20"  ,
               "20"  ,  "20" ,   "7" ,   "7"   ,
               "7"   ,  "7"  ,  "56" ,   "56" ,  "56"   ,
               "50"  ,  "50" ,   "50"  ,  "50"    ,
               "8"  ,  "8" ,   "8"   ,  "8"   ,
               "9"  ,  "9"  ,   "9"  ,  "9"   ,
               "11"  ,  "11" ,   "11"  ,  "11"   ,
               "42"  ,  "42" ,   "42"  ,  "44"   ,
               "44"   ,  "44"  ,   "44"   ,  "14"   ,
               "14"   ,  "14"  ,   "29" ,  "29"  ,
               "29"  ,  "46"  , "46" ,  "46"   ,
               "46"  ,  "16"   , "16"  ,  "16"   ,
               "16"  ,  "49"   , "49"  ,  "49"   ,
               "49"  ,  "15"   , "15"  ,  "15"   ,
               "15"  ,  "28"   , "28"  ,  "28"   ,
               "28"  ,  "24"  , "24"  ,  "24"   ,
               "24"  ,  "27"   , "27"  ,  "27"   ,
               "27"  ,  "30"   , "30"  ,  "30"   ,
               "30"  ,  "36"   , "36"  ,  "36"   ,
               "36"  ,  "37"   , "37"  ,  "37"   ,
               "38"  ,  "38"   , "38"  ,  "38"   ,
               "39"  ,  "39"   , "39"  ,  "39"   ,
               "43"  ,  "43"   , "43"  ,  "43"   ,
               "45"  ,  "45"   , "45"  ,  "45"   ,
               "52"  ,  "52"   , "52"  ,  "52"   ,
               "58"  ,  
               "58" ,  "58"  , "17"  ,  "17"  ,
               "17"  ,  "17"   , "22"  ,  "22"   ,
               "22"  ,  "22"  , "23"  ,  "23"   ,
               "23"  ,  "23"   , "23"  ,  "32"   ,
               "32"  ,  "32"   , "32"  ,  "32"   ,
               "48"  ,  "48"   , "48"  ,  "48"   ,
               "48"  )

pop_names_factor <- factor(pop_names)
print(pop_names_factor) 

snps_cleaned_genlight@pop <- pop_names_factor  

fst_wc_gl <- gl.fst.pop(snps_cleaned_genlight, 
                        nboots = 1000, 
                        percent = 95, 
                        nclusters = 1, 
                        verbose = 2) 

write.csv2(fst_wc_gl$Fsts, file = "snps_m4_tlo_outlier_lokusi_fst_boot_1000.csv")

write.csv2(fst_wc_gl$Pvalues, file = "snps_m4_tlo_outlier_lokusi_fst_boot_1000_pvalues.csv")


##IBD and IBE
D_fst_excel <- read.csv2("snps_m4_svi_lokusi_fst_boot_1000.csv", row.names = 1)
D_dist_geo_excel <- read.csv2("AD_geographic_distance_matrix.csv", row.names = 1)
D_dist_env <- read.csv2("IBD_tlo_distance_matrix.csv", row.names = 1)

ibd_fst_geo_pops <- gl.ibd(x = NULL, 
                          distance = "Fst", 
                          coordinates = "latlon", 
                          Dgen = D_fst_excel, 
                          Dgeo = D_dist_geo_excel, 
                          Dgeo_trans = "Dgeo",
                          Dgen_trans = "Dgen/(1-Dgen)", 
                          permutations = 1000, 
                          plot.out = TRUE) 

ibd_fst_geo_pops$mantel 

ibd_fst_env_pops <- gl.ibd(x = NULL, 
                           distance = "Fst", 
                           coordinates = "latlon", 
                           Dgen = D_fst_excel, 
                           Dgeo = D_dist_env,
                           Dgeo_trans = "Dgeo", 
                           Dgen_trans = "Dgen/(1-Dgen)",
                           permutations = 1000, 
                           plot.out = TRUE) 

ibd_fst_env_pops$mantel 


##BEDASSLE
env <- read.table("clipboard", sep="\t", header=T, row.names = 1)

bio2_dist=dist(env$bio2)
bio2_dist=as.matrix(bio2_dist)
bio4_dist=dist(env$bio4)
bio4_dist=as.matrix(bio4_dist)
bio8_dist=dist(env$bio8)
bio8_dist=as.matrix(bio8_dist)
bio9_dist=dist(env$bio9)
bio9_dist=as.matrix(bio9_dist)
bio16_dist=dist(env$bio16)
bio16_dist=as.matrix(bio16_dist)
bio18_dist=dist(env$bio18)
bio18_dist=as.matrix(bio18_dist)

names1=rep("_bio2",33)
names2=rep("_bio4",33)
names3=rep("_bio8",33)
names4=rep("_bio9",33)
names5=rep("_bio16",33)
names6=rep("_bio18",33)
names7=rownames(env) 

names=c(paste(names7, names1),paste(names7, names2),
        paste(names7, names3),paste(names7, names4),
        paste(names7, names5),paste(names7, names6))

names=sub(" ","",names)

env_matrix=cbind(bio2_dist,bio4_dist,bio8_dist,bio9_dist,bio16_dist,bio18_dist)

colnames(env_matrix)=names
rownames(env_matrix)=rownames(env)

write.csv(env_matrix, "BEDASSLE_environmental_distance_matrix.csv")

#random 1000 loci BEDASSLE input file
library(dartR)

svi_lokusi <- c(1:8537)

random_1000_lokusa <- sample(svi_lokusi, 
                         size = 1000, 
                         replace = FALSE) 
random_1000_lokusa <- sort(random_1000_lokusa) 
write.csv2(x = random_1000_lokusa, file = "popis_random_1000_lokusa.csv")

snps_cleaned_genlight <- gl.read.vcf("SNPs_m4_vcf_AD_cleaned_filtered_MAF_LD.vcf")
snps_cleaned_genlight <- gl.compliance.check(snps_cleaned_genlight)

snps_cleaned_genlight 

random_lokusi_koji_ostaju_vector <- random_1000_lokusa

random_lokusi_koji_ostaju_nazivi <- snps_cleaned_genlight@loc.names[random_lokusi_koji_ostaju_vector]

snps_cleaned_genlight_random_1000_lokusa <- gl.keep.loc(snps_cleaned_genlight, random_lokusi_koji_ostaju_nazivi)
snps_cleaned_genlight_random_1000_lokusa <- gl.compliance.check(snps_cleaned_genlight_random_1000_lokusa) 
snps_cleaned_genlight_random_1000_lokusa

snps_genind <- gl2gi(snps_cleaned_genlight_random_1000_lokusa)
is.genind(snps_genind)
snps_genind


snps_genpop <- genind2genpop(snps_genind, 
                             pop = NULL)  
is.genpop(snps_genpop)
snps_genpop                 
snps_genpop@tab[1:10,1:20] 

snps_allele_count_matrica <- as.matrix(snps_genpop@tab)

del <- seq(2, 
           ncol(snps_allele_count_matrica), 
           2) 

snps_allele_count_matrica <- snps_allele_count_matrica[,-del] 

library(PopGenReport)
snps_popgen_allele_rich <- allel.rich(snps_genind)
snps_popgen_allele_rich$pop.sizes

sample_size_matrica_obrnuta <- as.matrix(snps_popgen_allele_rich$pop.sizes)

sample_size_matrica <- t(sample_size_matrica_obrnuta)

write.csv(snps_allele_count_matrica,"bedassle_random_1000_snps_allele_count_matrica.csv")
write.csv(sample_size_matrica,"bedassle_random_1000_snps_sample_size_matrica.csv")


library(BEDASSLE)

allele_count=read.csv("bedassle_random_1000_snps_allele_count_matrica.csv", row.names = 1)
allele_count[,1:10] 
dim(allele_count)
allele_count_matrix <- as.matrix(allele_count)

sample_size=read.csv("bedassle_random_1000_snps_sample_size_matrica.csv", row.names = 1)
dim(sample_size)
sample_size[,1:10]
sample_size_matrix <- as.matrix(sample_size)

Geo <- read.csv2("BEDASSLE_geographic_distance_matrix.csv", row.names = 1, sep = ";")
geo_matrix <- as.matrix(Geo)

geo_effect <- sd(c(geo_matrix)) 
geo_matrix_sd <- geo_matrix/sd(c(geo_matrix))

env_dist <- read.csv("BEDASSLE_environmental_distance_matrix.csv", row.names = 1)
env_dist_matrix <- as.matrix(env_dist)

 #Eco = env_dist_matrix[,1:33] # bio2
 #Eco = env_dist_matrix[,34:66] # bio4
 #Eco = env_dist_matrix[,67:99] # bio8
 #Eco = env_dist_matrix[,100:132] # bio9
 Eco = env_dist_matrix[,133:165] # bio16
 #Eco = env_dist_matrix[,166:198] # bio18

env_effect <- sd(c(Eco)) 
env_matrix_sd <- Eco/sd(c(Eco))

MCMC_BB(counts=allele_count_matrix, 
        sample_sizes=sample_size_matrix,  
        D=geo_matrix_sd, 
        E=env_matrix_sd,
        k=nrow(allele_count_matrix), 
        loci=ncol(allele_count_matrix), 
        delta=0.0001, 
        aD_stp=0.01, 
        aE_stp=0.0005, 
        a2_stp=0.005,
        phi_stp=30,
        thetas_stp=0.1, 
        mu_stp=0.7, 
        ngen=8000000, 
        printfreq=5000, 
        savefreq=5000,
        samplefreq=250, 
        prefix="snps_random_1000_bedassle_bio16_v24_", 
        continue=FALSE, 
        continuing.params=NULL)


load("snps_random_1000_bedassle_bio16_v24.Robj")
layout(t(1:2)) 
plot(aD, xlab="MCMC generation", ylab="value", main="aD")
plot((aD_accept/aD_moves), xlab="MCMC generation", ylab="", main="aD acceptance", ylim=c(0,1)); abline(h=c(0.20, 0.70), lty=2, col="green")
plot(as.vector(aE), xlab="MCMC generation", ylab="value", main="aE")
plot((aE_accept/aE_moves), xlab="MCMC generation", ylab="", main="aE acceptance", ylim=c(0,1)); abline(h=c(0.20, 0.70), lty=2, col="green")
plot(a2, xlab="MCMC generation", ylab="value", main="a2")
plot((a2_accept/a2_moves), xlab="MCMC generation", ylab="", main="a2 acceptance", ylim=c(0,1)); abline(h=c(0.20, 0.70), lty=2, col="green")
plot(Prob, xlab="MCMC generation", main="log likelihood")
plot((mu_accept/mu_moves), xlab="MCMC generation", ylab="", main="mu acceptance", ylim=c(0,1) ); abline(h=c(0.20, 0.70), lty=2, col="green")
plot((thetas_accept/thetas_moves), xlab="MCMC generation", ylab="", main="thetas acceptance", ylim=c(0,1) ); abline(h=c(0.20, 0.70), lty=2, col="green")
plot((phi_accept/phi_moves), xlab="MCMC generation", ylab="", main="phi acceptance", ylim=c(0,1) ); abline(h=c(0.20, 0.70), lty=2, col="green")
hist((aE/aD),breaks=300,main="posterior of aE/aD ratio")

aD <- aD/geo_effect
aE <- aE/env_effect

aD <- aD[-c(1:16000)]
aE <- aE[-c(1:16000)]
mean(aE/aD) 
median(aE/aD)
sd(aE/aD)
min(aE/aD)
max(aE/aD) 

ratio_t_test <- t.test(aE/aD)
ratio_t_test$conf.int

posterior.predictive.sample("snps_random_1000_bedassle_bio16_v24_MCMC_output1.Robj", 2000, "snps_random_1000_bedassle_bio16_v24_posterior")

plot_posterior_predictive_samples("snps_random_1000_bedassle_bio16_v24_posterior.Robj", 
                                  save.figure = NULL,
                                  figure.name = NULL)


##PCAdapt
library(pcadapt)
library(qvalue)
library(dartR)
library(qqman)

path_to_file <- "gl_geno.lfmm"
filename <- read.pcadapt(path_to_file, type = "lfmm")

x <- pcadapt(input = filename, K = 20) 

plot(x, option = "screeplot")
plot(x, option = "screeplot", K = 10)

snps_pcadapt <- pcadapt(filename, K = 2) 
summary(snps_pcadapt)

##Bonferroni correction
p_adjusted_pcadapt <- p.adjust(snps_pcadapt$pvalues, method = "bonferroni")

alpha <- 0.05
bonferroni_threshold <- alpha/length(snps_pcadapt$pvalues) #5,856858e-06

snps_pcadapt_pozicije_bonf_aplha_0.05 <- which(p_adjusted_pcadapt < alpha)

snps_pcadapt_pozicije_bonf_aplha_0.05_df <- as.data.frame(snps_pcadapt_pozicije_bonf_aplha_0.05)
colnames(snps_pcadapt_pozicije_bonf_aplha_0.05_df) <- "index"
write.xlsx(snps_pcadapt_pozicije_bonf_aplha_0.05_df, file = "Pcadapt_signif_bonf_0.05.xlsx")


##LFMM
library(adegenet)
library(vcfR)
library(dartR)
library(LEA)
library(qvalue)

snps_cleaned_genlight <- gl.read.vcf("SNPs_m4_vcf_AD_cleaned_filtered_MAF_LD.vcf")
snps_cleaned_genlight <- gl.compliance.check(snps_cleaned_genlight) 

snps_cleaned_genlight 
pop(snps_cleaned_genlight) 

pop_names <- c("21"  ,  "21" ,   "21"  ,   "21" ,  
               "20"  ,
               "20"  ,  "20" ,   "7" ,   "7"   ,
               "7"   ,  "7"  ,  "56" ,   "56" ,  "56"   ,
               "50"  ,  "50" ,   "50"  ,  "50"    ,
               "8"  ,  "8" ,   "8"   ,  "8"   ,
               "9"  ,  "9"  ,   "9"  ,  "9"   ,
               "11"  ,  "11" ,   "11"  ,  "11"   ,
               "42"  ,  "42" ,   "42"  ,  "44"   ,
               "44"   ,  "44"  ,   "44"   ,  "14"   ,
               "14"   ,  "14"  ,   "29" ,  "29"  ,
               "29"  ,  "46"  , "46" ,  "46"   ,
               "46"  ,  "16"   , "16"  ,  "16"   ,
               "16"  ,  "49"   , "49"  ,  "49"   ,
               "49"  ,  "15"   , "15"  ,  "15"   ,
               "15"  ,  "28"   , "28"  ,  "28"   ,
               "28"  ,  "24"  , "24"  ,  "24"   ,
               "24"  ,  "27"   , "27"  ,  "27"   ,
               "27"  ,  "30"   , "30"  ,  "30"   ,
               "30"  ,  "36"   , "36"  ,  "36"   ,
               "36"  ,  "37"   , "37"  ,  "37"   ,
               "38"  ,  "38"   , "38"  ,  "38"   ,
               "39"  ,  "39"   , "39"  ,  "39"   ,
               "43"  ,  "43"   , "43"  ,  "43"   ,
               "45"  ,  "45"   , "45"  ,  "45"   ,
               "52"  ,  "52"   , "52"  ,  "52"   ,
               "58"  ,  
               "58" ,  "58"  , "17"  ,  "17"  ,
               "17"  ,  "17"   , "22"  ,  "22"   ,
               "22"  ,  "22"  , "23"  ,  "23"   ,
               "23"  ,  "23"   , "23"  ,  "32"   ,
               "32"  ,  "32"   , "32"  ,  "32"   ,
               "48"  ,  "48"   , "48"  ,  "48"   ,
               "48"  )

pop_names_factor <- factor(pop_names)
print(pop_names_factor) 

snps_cleaned_genlight@pop <- pop_names_factor  


#sNMF 
gl2geno(snps_cleaned_genlight, 
        outfile = "gl_geno", 
        outpath = getwd()) 

project = NULL 

project = snmf("gl_geno.geno", 
               K = 1:10, 
               entropy = TRUE, 
               repetitions = 20,
               alpha = 100, 
               iterations = 100000, 
               project = "new") 

plot(project, col = "blue", pch = 19, cex = 1.2)

best = which.min(cross.entropy(project, K = 3))

my.colors <- c("tomato", "olivedrab",
               "lightblue")

barchart(project, 
         K = 3, 
         run = best, 
         border = NA, 
         space = 0, 
         col = my.colors, 
         xlab = "Individuals", 
         ylab = "Ancestry proportions", 
         main = "Ancestry matrix") -> bp 

project_snmf = load.snmfProject("gl_geno.snmfProject")

best = which.min(cross.entropy(project_snmf, K = 3))

impute(project_snmf, "gl_geno.lfmm", 
       method = 'mode', 
       K = 3, 
       run = best) 

#LFMM Bio18
project_lfmm_drought_index = NULL 
project_lfmm_drought_index = lfmm("gl_geno_lfmm_imputed.lfmm", 
               "drought_index.env", 
               K = 3, 
               iterations = 100000, 
               burnin = 50000, 
               repetitions = 20, 
               project = "new") 

p_lfmm_drought_index = lfmm.pvalues(project_lfmm_drought_index, K = 3)

pvalues_lfmm_drought_index = p_lfmm_drought_index$pvalues

hist(pvalues_lfmm_drought_index, col = "grey")


##Bonferroni correction
p_adjusted_drought_index <- p.adjust(pvalues_lfmm_drought_index, method = "bonferroni")

alpha <- 0.05
bonferroni_threshold <- alpha/length(pvalues_lfmm_drought_index) #5,856858e-06

snps_lfmm_drought_index_pozicije_bonf_aplha_0.05 <- which(p_adjusted_drought_index < alpha)

snps_lfmm_drought_index_pozicije_bonf_aplha_0.05_df <- as.data.frame(snps_lfmm_drought_index_pozicije_bonf_aplha_0.05)
colnames(snps_lfmm_drought_index_pozicije_bonf_aplha_0.05_df) <- "index"
write.xlsx(snps_lfmm_drought_index_pozicije_bonf_aplha_0.05_df, file = "LFMM_drought_index_annual_signif_bonf_0.05.xlsx")


##Circos plot
library(dplyr)
library(openxlsx)
library(GenomicRanges)

chr_table <- read.csv("../Circos_plot/scilla_chromosome_general.csv")

chr_Sizes <- chr_table$end
names(chr_Sizes) <- chr_table$chr
print(chr_Sizes) 

bins <- tileGenome(chr_Sizes, 
                   tilewidth=5000000, 
                   cut.last.tile.in.chrom=T) 

print(bins) 

matrix_chr <- as.data.frame(granges(bins))
matrix_chr <- matrix_chr[,-5]
matrix_chr['snps_count'] = 0

snp_position_table <- read.xlsx("Scilla_tlo_bayescenv_lfmm_outlier_loci_novo_bonf_corr_circos_plot.xlsx", colNames = T)

num_rows_snp_table <- nrow(snp_position_table)
num_rows_chr_table <- nrow(matrix_chr)       

for (x in 1:num_rows_snp_table){
  
  for (y in 1:num_rows_chr_table){
    
    if (snp_position_table$chr[x] == matrix_chr$seqnames[y]){
      
      if (between(snp_position_table$position[x], matrix_chr$start[y], matrix_chr$end[y])){
        matrix_chr$snps_count[y] = matrix_chr$snps_count[y] + 1
      }
    }
  }
}

sum(matrix_chr$snps_count)

final_matrix <- matrix_chr[,-4]

write.csv(final_matrix, "shiny_circos_5MB.csv", row.names = FALSE)

shiny::runGitHub("shinyCircos", "venyao")  


##Venn diagram
library(ggvenn)

signifikantni_lokusi <- readxl::read_xlsx("signifikantni_lokusi_Venn_diagram_novo_bonf.xlsx", col_names=TRUE)

bayescan <- as.vector(signifikantni_lokusi$BayeScan)
pcadapt <- as.vector(signifikantni_lokusi$PCAdapt)
pcadapt <- unique(pcadapt) 
pcadapt <- sort(pcadapt)

lfmm_bio2 <- as.vector(signifikantni_lokusi$LFMM_Bio2)
lfmm_bio4 <- as.vector(signifikantni_lokusi$LFMM_Bio4)
lfmm_bio8 <- as.vector(signifikantni_lokusi$LFMM_Bio8)
lfmm_bio9 <- as.vector(signifikantni_lokusi$LFMM_Bio9)
lfmm_bio16 <- as.vector(signifikantni_lokusi$LFMM_Bio16)
lfmm_bio18 <- as.vector(signifikantni_lokusi$LFMM_Bio18)
lfmm_tlo <- as.vector(signifikantni_lokusi$LFMM_tlo)
lfmm_svi <- c(lfmm_bio2,lfmm_bio4,lfmm_bio8,lfmm_bio9,lfmm_bio16,lfmm_bio18)
lfmm <- unique(lfmm_svi)
lfmm <- sort(lfmm)

bayescenv_bio2 <- as.vector(signifikantni_lokusi$BayeScEnv_Bio2)
bayescenv_bio4 <- as.vector(signifikantni_lokusi$BayeScEnv_Bio4)
bayescenv_bio8 <- as.vector(signifikantni_lokusi$BayeScEnv_Bio8)
bayescenv_bio9 <- as.vector(signifikantni_lokusi$BayeScEnv_Bio9)
bayescenv_bio16 <- as.vector(signifikantni_lokusi$BayeScEnv_Bio16)
bayescenv_bio18 <- as.vector(signifikantni_lokusi$BayeScEnv_Bio18)
bayescenv_tlo <- as.vector(signifikantni_lokusi$BayeScEnv_tlo)
bayescenv_svi <- c(bayescenv_bio2,bayescenv_bio4,bayescenv_bio8,bayescenv_bio9,bayescenv_bio16,bayescenv_bio18)
bayescenv <- unique(bayescenv_svi)
bayescenv <- sort(bayescenv)

x <- list(BayeScan=bayescan, PCAdapt=pcadapt, LFMM=lfmm, BayeScEnv=bayescenv)

ggvenn(
  x, 
  fill_color = c("#0073C2FF", "#EFC000FF", "#868686FF", "#CD534CFF"), 
  stroke_size = 0.5, 
  set_name_size = 4, 
  show_percentage = FALSE, 
  fill_alpha = 0.5
)

y <- list(BayeScan=bayescan, PCAdapt=pcadapt, LFMM=lfmm_tlo, BayeScEnv=bayescenv_tlo)

ggvenn(
  y, 
  fill_color = c("#0073C2FF", "#EFC000FF", "#868686FF", "#CD534CFF"), 
  stroke_size = 0.5, 
  set_name_size = 4, 
  show_percentage = FALSE, 
  fill_alpha = 0.5
)


##Delta divergence
library(openxlsx)

fst_mead_vs_mead <- read.delim("Delta_divergence_results/pixy_fst_delta_div_chunk1.txt")

fst_mead_vs_dol <- read.delim("Fst_results/pixy_fst_chunk1.txt")

fst_mead_vs_mead_avg <- fst_mead_vs_dol
fst_mead_vs_mead_avg$avg_wc_fst <- NA
fst_mead_vs_mead_avg$no_snps <- NA
fst_mead_vs_mead_avg$pop2 <- "meadow"

for (i in 1:nrow(fst_mead_vs_mead_avg))
{
  fst_mead_mead_window_rows <- which(fst_mead_vs_mead$chromosome == fst_mead_vs_mead_avg$chromosome[i])
  fst_mead_vs_mead_window <- fst_mead_vs_mead[fst_mead_mead_window_rows,]
  
  fst_mead_mead_window_rows_chr_pos <- which(fst_mead_vs_mead_window$window_pos_1 == fst_mead_vs_mead_avg$window_pos_1[i])
  fst_mead_mead_window_chr_pos <- fst_mead_vs_mead_window[fst_mead_mead_window_rows_chr_pos,]
  
  fst_mead_vs_mead_avg$avg_wc_fst[i] <- mean(fst_mead_mead_window_chr_pos$avg_wc_fst, na.rm = T)
  fst_mead_vs_mead_avg$no_snps[i] <- mean(fst_mead_mead_window_chr_pos$no_snps)
}

na_windows_fst_mead_vs_mead_avg <- which(is.na(fst_mead_vs_mead_avg$avg_wc_fst))

delta_div <- fst_mead_vs_dol[,3:5]
delta_div$delta_div <- fst_mead_vs_mead_avg$avg_wc_fst - fst_mead_vs_dol$avg_wc_fst

delta_div <- delta_div[-na_windows_fst_mead_vs_mead_avg,]

write.xlsx(delta_div, "delta_divergence_chunk1.xlsx")

#RAXML Invariant sites filter

library(dartR)
library(openxlsx)

snps_cleaned_genlight <- gl.read.vcf("SNPs_m4_vcf_AD_cleaned_filtered_MAF_LD_oznake_slova.vcf")
snps_cleaned_genlight <- gl.compliance.check(snps_cleaned_genlight)
snps_cleaned_genlight

invariant_sites_index <- which(snps_cleaned_genlight@other$loc.metrics$FreqHomSnp == 0)
invariant_sites <- snps_cleaned_genlight@loc.names[invariant_sites_index]

snps_cleaned_genlight_raxml <- gl.drop.loc(snps_cleaned_genlight, loc.list = invariant_sites)
snps_cleaned_genlight_raxml <- gl.compliance.check(snps_cleaned_genlight_raxml)
snps_cleaned_genlight_raxml <- gl.recalc.metrics(snps_cleaned_genlight_raxml)
snps_cleaned_genlight_raxml

which(snps_cleaned_genlight_raxml@other$loc.metrics$FreqHomSnp == 0)

chr_names <- snps_cleaned_genlight_raxml@chromosome
chr_names_correct <- paste0("contig", chr_names)
chr_names_correct_factor <- as.factor(chr_names_correct)

snps_cleaned_genlight_raxml@other$loc.metrics$position <- snps_cleaned_genlight_raxml@position
snps_cleaned_genlight_raxml@other$loc.metrics$chromosome <- chr_names_correct_factor
snps_cleaned_genlight_raxml@chromosome <- chr_names_correct_factor

gl2vcf(snps_cleaned_genlight_raxml,
       outfile = "SNPs_m4_vcf_AD_cleaned_filtered_MAF_raxml_filter",
       outpath = getwd(),
       snp_pos='position',
       snp_chr = 'chromosome'
)

snps_cleaned_genlight_check <- gl.read.vcf("razlicite_kombinacije/SNPs_m4_vcf_AD_cleaned_filtered_MAF_raxml_filter.vcf")
snps_cleaned_genlight_check <- gl.compliance.check(snps_cleaned_genlight_check)
snps_cleaned_genlight_check
snps_cleaned_genlight_check@chromosome
snps_cleaned_genlight_check@position


#Outlier SNPs per outlier windows
library(openxlsx)
library(dplyr)

#load data
fst_windows <- read.delim("pixy_fst_spojeno.txt")
outliers <- read.xlsx("Scilla_tlo_bayescenv_lfmm_outlier_loci_novo_bonf_corr_for_fst_windows.xlsx")

fst_windows$outlier_snps <- 0

num_rows_snp_table <- nrow(outliers)
num_rows_window_table <- nrow(fst_windows)


for (x in 1:num_rows_snp_table){
  
  for (y in 1:num_rows_window_table){
    
    if (outliers$kromosom[x] == fst_windows$chromosome[y]){
      
       if (between(outliers$pozicija[x], fst_windows$window_pos_1[y], fst_windows$window_pos_2[y])){
        fst_windows$outlier_snps[y] = fst_windows$outlier_snps[y] + 1
      }
    }
  }
}

sum(fst_windows$outlier_snps)

#get fst outlier windows
# threshold = 0.834132
fst_outlier_windows <- fst_windows[which(fst_windows$avg_wc_fst > 0.834132), ]

fst_non_outlier_windows <- fst_windows[-which(fst_windows$avg_wc_fst > 0.834132), ]

write.xlsx(fst_outlier_windows[,c(3,4,5,6,8)], "fst_outlier_windows_outlier_snps.xlsx")

write.xlsx(fst_non_outlier_windows[,c(3,4,5,6,8)], "fst_non_outlier_windows_outlier_snps.xlsx")

#t-test
t.test(fst_outlier_windows$outlier_snps, fst_non_outlier_windows$outlier_snps)


#PIXY DXY FST and delta divergence plots

# Load necessary libraries
library(ggplot2)
library(dplyr)
library(gridExtra)  # Needed for stacking plots

# Read the DXY data
dxy_data <- read.table("pixy_dxy_5000000_spojeno.txt", header=TRUE, sep="\t")

# Create a new column for the midpoint of the window
dxy_data$genome_pos <- (dxy_data$window_pos_1 + dxy_data$window_pos_2) / 2

# Convert chromosome to a factor ordered from 1 to 13
dxy_data$chromosome <- factor(dxy_data$chromosome, levels = as.character(1:13))

# Order data by chromosome and genome position
dxy_data <- dxy_data %>% arrange(chromosome, genome_pos)

# Compute chromosome offsets for spacing
chromosome_offsets <- dxy_data %>%
  group_by(chromosome) %>%
  summarise(chr_offset = max(genome_pos)) %>%
  mutate(chr_offset = cumsum(lag(chr_offset, default = 0)))

# Merge offsets into the DXY dataset
dxy_data <- dxy_data %>%
  left_join(chromosome_offsets, by = "chromosome") %>%
  mutate(cumulative_pos = genome_pos + chr_offset)

# Read the FST data
fst_data <- read.table("pixy_fst_spojeno.txt", header=TRUE, sep="\t")

# Create a new column for the midpoint of the window
fst_data$genome_pos <- (fst_data$window_pos_1 + fst_data$window_pos_2) / 2

# Convert chromosome to a factor ordered from 1 to 13
fst_data$chromosome <- factor(fst_data$chromosome, levels = as.character(1:13))

# Order FST data by chromosome and genome position
fst_data <- fst_data %>% arrange(chromosome, genome_pos)

# Merge chromosome offsets into the FST dataset
fst_data <- fst_data %>%
  left_join(chromosome_offsets, by = "chromosome") %>%
  mutate(cumulative_pos = genome_pos + chr_offset)

# Read the Delta Divergence data
delta_div_data <- read.table("delta_div_spojeno.txt", header=TRUE, sep="\t")

# Create a new column for the midpoint of the window
delta_div_data$genome_pos <- (delta_div_data$window_pos_1 + delta_div_data$window_pos_2) / 2

# Convert chromosome to a factor ordered from 1 to 13
delta_div_data$chromosome <- factor(delta_div_data$chromosome, levels = as.character(1:13))

# Order Delta Divergence data by chromosome and genome position
delta_div_data <- delta_div_data %>% arrange(chromosome, genome_pos)

# Merge chromosome offsets into the Delta Divergence dataset
delta_div_data <- delta_div_data %>%
  left_join(chromosome_offsets, by = "chromosome") %>%
  mutate(cumulative_pos = genome_pos + chr_offset)

# Define alternating black/gray colors for chromosomes
chrom_colors <- rep(c("black", "gray50"), length.out = length(unique(dxy_data$chromosome)))

# Create the DXY plot
dxy_plot <- ggplot(dxy_data, aes(x=cumulative_pos, y=avg_dxy, color=factor(chromosome))) +
  geom_line(linewidth=1) +  
  scale_color_manual(values = chrom_colors) +  
  theme_classic() +  
  labs(title="Average DXY across the Genome", x="Genomic Position (bp)", y="Average DXY", color="Chromosome") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  guides(color = "none") +  
  geom_smooth(method = "loess", color = "red", size = 1)  

# Create the FST plot
fst_plot <- ggplot(fst_data, aes(x=cumulative_pos, y=avg_wc_fst, color=factor(chromosome))) +
  geom_line(linewidth=1) +  
  scale_color_manual(values = chrom_colors) +  
  theme_classic() +  
  labs(title="Average FST across the Genome", x="Genomic Position (bp)", y="Average FST", color="Chromosome") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  guides(color = "none") +  
  geom_smooth(method = "loess", color = "blue", size = 1)  

# Create the Delta Divergence plot
delta_div_plot <- ggplot(delta_div_data, aes(x=cumulative_pos, y=delta_div, color=factor(chromosome))) +
  geom_line(linewidth=1) +  
  scale_color_manual(values = chrom_colors) +  
  theme_classic() +  
  labs(title="Δ Divergence across the Genome", x="Genomic Position (bp)", y="Δ Divergence", color="Chromosome") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  guides(color = "none") +  
  geom_smooth(method = "loess", color = "green", size = 1)  

# Arrange the plots in a grid (stacking them vertically)
combined_plot <- grid.arrange(dxy_plot, fst_plot, delta_div_plot, ncol = 1)

# Save the combined plot
ggsave("DXY_FST_DeltaDiv_GenomePlot.png", plot = combined_plot, width = 18, height = 16, dpi = 300)


#LD DECAY

#import TASSEL LD output file
ld <- read.delim(file.choose() , stringsAsFactors = FALSE, header = TRUE, sep = "\t")
str (ld)

#remove sites that have NaN for distance or r2
ld_sub <- ld[ld$R.2 != "NaN", ]
ld_sub$dist <- as.numeric(ld_sub$Dist_bp)
ld_sub2 <- ld_sub[ld_sub$dist != "NaN",]
ld_sub2$rsq <- ld_sub2$R.2

file <- ld_sub2[,c(1,2,7,8,15:19)]

#c valuse range from about 0.5 to 2 , start with 0.1
Cstart <- c(C=0.1)

#fit a non linear model using the arbitrary Cvaluse
#N is the number of the genoytpes that have the SNP site

modelC <- nls(rsq ~ ( (10+C*dist)/( (2+C*dist) * (11+C*dist) )) *
                ( 1+( (3+C*dist) * (12+12*C*dist+(C*dist)^2) ) / ( 2*N*(2+C*dist) * (11+C*dist) ) ),
              data=file, start=Cstart, control=nls.control(maxiter=100))

#extract rho, the recombination parameter in 4NR
rho <- summary (modelC)$parameters[1]

#feed the new value of the rho to obtain LD values adjusted for their distances along the chromosome/geno
newrsq <- ( (10+rho*file$dist) / ( (2+rho*file$dist) * (11+rho*file$dist) ) ) *
  ( 1 + ( (3+rho * file$dist) * (12+12*rho*file$dist + (rho*file$dist)^2) ) /
      (2*file$N*(2+rho*file$dist) * (11+rho*file$dist) ) )

newfile <- data.frame(file$dist, newrsq)

maxld <-max(newfile$newrsq,na.rm=TRUE)
halfdecay =maxld*0.5
halfdecaydist <- newfile$file.dist[which.min(abs(newfile$newrsq-halfdecay))]
newfile <- newfile[order(newfile$file.dist),]

newfile <- newfile[!is.na(newfile$file.dist) & !is.na(newfile$newrsq), ]
newfile <- newfile[!is.na(newfile$file.dist) & !is.na(newfile$newrsq), ]
newfile <- newfile[order(newfile$file.dist), ]


#plotting the values
tiff("ld_decay.tiff")
mar.default <- c(5,4,4,2) +0.1
par(mar=mar.default + c(0, 4, 0, 0))
plot(file$dist, file$rsq, pch=".", cex=2, xlab="Distance (bp)", ylab=expression(LD ~ (R^2)), col="grey")
lines(newfile$file.dist, newfile$newrsq, col="red", lwd=2)
abline(h=0.2, col="blue")
abline(v=halfdecaydist, col="green")
mtext(round(halfdecaydist,2), side=1, line=0.05, at=halfdecaydist, cex=0.75, col="green")
dev.off()

#diversity plots

# Load the necessary libraries
library(ggplot2)
library(gridExtra)

# Read the data into R
df <- read.table("Diversity_50_250.txt", header = TRUE, sep = "\t")  # Adjust file name and separator if needed

# Check the first few rows to ensure data is loaded correctly
head(df)

# Create a vector of alternating black and gray colors for the 13 chromosomes
chromosome_colors <- rep(c("black", "gray"), length.out = 13)  # Alternates black and gray for 13 chromosomes

# Plot Pi (nucleotide diversity) with chromosome-based coloring
p1 <- ggplot(df, aes(x = MidSite, y = PiPerBP, color = as.factor(Chromosome))) +
  geom_line(linewidth = 1) +
  scale_color_manual(values = chromosome_colors) +  # Use the black and gray colors
  labs(x = "Genomic position (kb)", y = "π (Nucleotide Diversity)", title = "Nucleotide Diversity (π)") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  guides(color = "none")  # Remove the legend

# Plot Theta (Watterson’s theta) with chromosome-based coloring
p2 <- ggplot(df, aes(x = MidSite, y = ThetaPerBP, color = as.factor(Chromosome))) +
  geom_line(linewidth = 1) +
  scale_color_manual(values = chromosome_colors) +  # Use the black and gray colors
  labs(x = "Genomic position (kb)", y = "θ (Watterson's Theta)", title = "Watterson's Theta (𝜃)") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  guides(color = "none")  # Remove the legend

# Plot Tajima's D with chromosome-based coloring
p3 <- ggplot(df, aes(x = MidSite, y = TajimaD, color = as.factor(Chromosome))) +
  geom_line(linewidth = 1) +
  scale_color_manual(values = chromosome_colors) +  # Use the black and gray colors
  labs(x = "Genomic position (kb)", y = "Tajima's D", title = "Tajima's D") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  guides(color = "none")  # Remove the legend

# Print the plots
p1
p2
p3

# Arrange the plots in a grid
grid.arrange(p1, p2, p3, ncol = 1)  # This will stack the plots vertically

# Add smoothing (e.g., using a moving average or LOESS)
p1 <- p1 + geom_smooth(method = "loess", color = "blue", size = 1)
p2 <- p2 + geom_smooth(method = "loess", color = "green", size = 1)
p3 <- p3 + geom_smooth(method = "loess", color = "red", size = 1)

# Save the combined plot to a file
ggsave("nucleotide_diversity_plots.png", grid.arrange(p1, p2, p3, ncol = 1), width = 10, height = 15)

# Or save individual plots
ggsave("pi_plot.png", p1, width = 10, height = 5)
ggsave("theta_plot.png", p2, width = 10, height = 5)
ggsave("tajimaD_plot.png", p3, width = 10, height = 5)