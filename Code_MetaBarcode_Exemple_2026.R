##################################################################
############## 5 décembre 2024 MetaBarCode Roscoff ###############
##################################################################

if(!requireNamespace("BiocManager")){
  install.packages("BiocManager")
}
BiocManager::install("phyloseq")

devtools::install_github("vmikk/metagMisc")
library(metagMisc) # indices de diversité phylogénétiques

devtools::install_github("Russel88/MicEco")
library(MicEco)# extension de phyloseq: analysis for microbial community data

if(!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
install.packages("file2meco", repos = BiocManager::repositories())

#  les packages #

lapply(c("ade4", "picante", "vegan", "phytools", 
         "ape", "tidyverse", 
         "RColorBrewer", "BAT", "phyloseq", "file2meco", "microeco"), 
       require, character.only = TRUE)

#library(phyloseq)
#library(file2meco)
#library(microeco)


##################################################################
##################################################################
##################################################################

#setwd("/Users/frigal001/Documents/METABARDOCE")

load("ps_sub.Rdata") # Importer les données #

ps_sub


dim(ps_sub@otu_table)

str(ps_sub@sam_data)

phytools::plotTree(ps_sub@phy_tree, fsize=0.1) # ultrametric ??

#tree_peat_ultra <- ape::chronos(Data_PhyloDiv_Peat$tree)


################################################################################## 
################################################################################## 
################################################################################## 

###################### Analyses diversité Taxonomique standard ###################

mds <- vegan::metaMDS(t(ps_sub@otu_table)) # NMDS avec Bray Curtis

df_mds <- data.frame(mds$points, ps_sub@sam_data)

# avec Habitats & PH

ggplot(df_mds, aes(MDS1, MDS2, color = HAB, size=PH)) + geom_point() + theme_bw() +
  scale_size_binned(range = c(0.1, 7), name="pH") + scale_colour_brewer(palette = "Set1", name="Habitats")

# avec Campagnes & PH

ggplot(df_mds, aes(MDS1, MDS2, color = CAMP, size=PH)) + geom_point() + theme_bw() +
  scale_size_binned(range = c(0.1, 7), name="pH") + scale_colour_brewer(palette = "Dark2", name="Campagnes")



# Indices de diversité: Nombre de Hill

Hills <- vegan::renyi(t(ps_sub@otu_table), scales = c(0, 1, 2), hill=TRUE)

colnames(Hills) <- c("S", "eH", "InvS") # S = Richesse; eH = exp Shannon; InvS = Inverse Simpson

df_mds_diversity <- data.frame(df_mds, Hills)

ggplot(df_mds_diversity, aes(HAB, eH, color=HAB)) + geom_boxplot() + theme_bw() + 
  labs(x = "Habitats", y=expression(paste("e"^"H'", sep=""))) + ylim(c(0, 30)) +
  scale_colour_brewer(palette = "Set1", name="Habitats")

ggplot(df_mds_diversity, aes(CAMP, eH, color=CAMP)) + geom_boxplot() + theme_bw() +
  labs(x = "Campagnes", y=expression(paste("e"^"H'", sep=""))) + ylim(c(0, 30)) +
  scale_colour_brewer(palette = "Dark2", name="Campagnes")

ggplot(df_mds_diversity, aes(PH, eH, color=PH)) + geom_point() + 
  geom_smooth(method="loess", se=F, color="black") + theme_bw() +
  labs(x = "pH", y=expression(paste("e"^"H'", sep=""))) + ylim(c(0, 30)) +
  scale_color_gradient(low = "yellow", high = "red")



######################## Analyses diversité phylogénétique  ######################

# voir aussi phyloseq_phylo_div du package metagMisc mais ne prend pas en compte 
# l'abundance et aussi le package picante.
# Ici on va utiliser le package BAT: Cardoso, P., Rigal, F., & Carvalho, J. C. (2015). BAT–Biodiversity Assessment Tools, an R package for the measurement and estimation of alpha and beta taxon, phylogenetic and functional diversity. Methods in Ecology and Evolution, 6(2), 232-236.
# Voir Mammola, S., & Cardoso, P. (2020). Functional diversity metrics using kernel density n‐dimensional hypervolumes. Methods in Ecology and Evolution, 11(8), 986-995.

library(BAT)

phylo_rich <- BAT::alpha(t(ps_sub@otu_table), ps_sub@phy_tree)

phylo_disp <- BAT::dispersion(t(ps_sub@otu_table), ps_sub@phy_tree)

phylo_even <- BAT::evenness(t(ps_sub@otu_table), ps_sub@phy_tree)

#phylo_rich <- picante::pd(Data_PhyloDiv_Peat$data_otu, Data_PhyloDiv_Peat$tree)

#phylo_disp <- picante::mpd(Data_PhyloDiv_Peat$data_otu, cophenetic(Data_PhyloDiv_Peat$tree))

#df_mds_diversity$"Phylo Richness" <- phylo_rich[,1] # sur picante

#df_mds_diversity$"Phylo Dispersion" <- phylo_disp # sur picante


df_mds_diversity$"Phylo Richness" <- phylo_rich[,1]

df_mds_diversity$"Phylo Dispersion" <- phylo_disp[,1]

df_mds_diversity$"Phylo Evenness" <- phylo_even[,1]


df_mds_diversity %>% pivot_longer(cols = c("Phylo Richness", "Phylo Dispersion", 
                                           "Phylo Evenness")) %>%
ggplot() + geom_boxplot(aes(HAB, value, color=HAB)) + theme_bw() + 
  labs(x = "Habitats", y="Index") +
  scale_colour_brewer(palette = "Set1", name="Habitats") + 
  facet_wrap(~name, scales = "free")


df_mds_diversity %>% pivot_longer(cols = c("Phylo Richness", "Phylo Dispersion", "Phylo Evenness")) %>%
  ggplot() + geom_point(aes(PH, value, color=PH)) + 
  geom_smooth(aes(PH, value), color="black") + theme_bw() +
  labs(x = "pH", y="Index") +
  scale_color_gradient(low = "yellow", high = "red") + facet_wrap(~name, scales = "free")


######################## Analyses en modèles nuls  ######################

# exemple matrice 3 x 3

mat <- matrix(c(0, 1, 1, 1, 1, 0, 0, 0, 0, 1, 1, 0), ncol = 3, nrow = 4)

mat

rowSums(mat);colSums(mat)

null <- permatswap(mat, method = "quasiswap", 
                   fixedmar="both", shuffle = "both", times = 2)

null$perm

rowSums(null$perm[[1]]);colSums(null$perm[[1]])



# Tester la structure phylogénétique au sein des communautés. Hypothese:

# Clustering SES negatif et < -2 pour communautés  avec pH faible du au filtre env.


# voir package vegan et picante #

# randomisation #

Nrep <- 100 # nombre de répetition #

# exemple pas par pas...on peut automatiser une partie avec picante
# on commence par crée les matrices où l'on va stocker les simulations

phylo_rich_rd_tx <- matrix(0, ncol=Nrep,  nrow = length(phylo_disp))

phylo_rich_rd_swap <- matrix(0, ncol=Nrep, nrow = length(phylo_disp))


phylo_disp_rd_tx <- matrix(0, ncol=Nrep,  nrow = length(phylo_disp))

phylo_disp_rd_swap <- matrix(0, ncol=Nrep, nrow = length(phylo_disp))


phylo_even_rd_tx <- matrix(0, ncol=Nrep,  nrow = length(phylo_disp))

phylo_even_rd_swap <- matrix(0, ncol=Nrep, nrow = length(phylo_disp))

# boucle for avec Nrep simulations

# deux runs par index: 1) avec la randomisation du noms des tips de l'arbre (picante::tipShuffle())
# 2) la randomisation de la matrice d'abondance avec picante::randomizeMatrix() 
# on choisira la modele independentswap tres bien adapté pour les matrices avec abondances
# voir Gotelli & Graves, 1996, maintient constant la richesse en espèces, la fréquence des espèces et l'abondance totale des espèces dans la matrice.

for (i in 1:Nrep)
{
  
  phylo_rich_rd_tx[,i] <- picante::pd(t(ps_sub@otu_table), picante::tipShuffle(ps_sub@phy_tree))$PD
  
  phylo_rich_rd_swap[,i] <- picante::pd(picante::randomizeMatrix(t(ps_sub@otu_table), 
                                                                 null.model = "independentswap"), 
                                        ps_sub@phy_tree)$PD
  
  
  phylo_disp_rd_tx[,i] <- picante::mpd(t(ps_sub@otu_table), picante::taxaShuffle(cophenetic(ps_sub@phy_tree)), TRUE)
  
  phylo_disp_rd_swap[,i] <- picante::mpd(picante::randomizeMatrix(t(ps_sub@otu_table), 
                                                                  null.model = "independentswap"), 
                                         cophenetic(ps_sub@phy_tree), TRUE)
  
  
  phylo_even_rd_tx[,i] <- BAT::evenness(t(ps_sub@otu_table), picante::tipShuffle(ps_sub@phy_tree))
  
  phylo_even_rd_swap[,i] <- BAT::evenness(picante::randomizeMatrix(t(ps_sub@otu_table), null.model = "independentswap"), ps_sub@phy_tree)
  
  print(i)
  
}




# calculs des Standard effect size #

SESrich_tx <- (phylo_rich - apply(phylo_rich_rd_tx, 1, mean)) / apply(phylo_rich_rd_tx, 1, sd)

SESrich_swap <- (phylo_rich - apply(phylo_rich_rd_swap, 1, mean)) / apply(phylo_rich_rd_swap, 1, sd)


SESdisp_tx <- (phylo_disp - apply(phylo_disp_rd_tx, 1, mean)) / apply(phylo_disp_rd_tx, 1, sd)

SESdisp_swap <- (phylo_disp - apply(phylo_disp_rd_swap, 1, mean)) / apply(phylo_disp_rd_swap, 1, sd)


SESeven_tx <- (phylo_even - apply(phylo_even_rd_tx, 1, mean)) / apply(phylo_even_rd_tx, 1, sd)

SESeven_swap <- (phylo_even - apply(phylo_even_rd_swap, 1, mean)) / apply(phylo_even_rd_swap, 1, sd)

# on va s'interessé plus particulierement aux swaps


df_mds_diversity$"SES phylo richness" <- SESrich_swap[,1]

df_mds_diversity$"SES phylo dispersion" <- SESdisp_swap[,1]

df_mds_diversity$"SES phylo evenness" <- SESeven_swap[,1]


df_mds_diversity %>% pivot_longer(cols = c("SES phylo richness", "SES phylo dispersion")) %>%
  ggplot() + geom_boxplot(aes(HAB, value, color=HAB)) + theme_bw() + 
  labs(x = "Habitats", y="Index") +
  scale_colour_brewer(palette = "Set1", name="Habitats") + 
  ylim(c(-4, 4)) +
  geom_hline(yintercept = 0, lty=2, color="grey40") +
  facet_wrap(~name, scales = "free")

tapply(df_mds_diversity$`SES phylo richness`, df_mds_diversity$HAB, wilcox.test)
tapply(df_mds_diversity$`SES phylo dispersion`, df_mds_diversity$HAB, wilcox.test)
#tapply(df_mds_diversity$`SES phylo evenness`, df_mds_diversity$HAB, wilcox.test)


df_mds_diversity %>% pivot_longer(cols = c("SES phylo richness", "SES phylo dispersion")) %>%
 mutate(pv = ifelse(value < -1.96 | value > 1.96, "red", "green4")) %>%
  ggplot() + geom_point(aes(PH, value, color=pv)) + scale_color_identity() +
  geom_smooth(aes(PH, value), color="black", se=F) + theme_bw() +
  labs(x = "pH", y="SES") +
  geom_hline(yintercept = 0, lty=2, color="grey40") +
  facet_wrap(~name, scales = "free")


# beta diversity phylo #

# voir BAT::beta fonction pour beta PD / FD avec décomposition mais long quand bcp especes#
#  ici on va utiliser les fonctions de base de picante avec phylo Sorensen (=unifrac avec sorensen)
# et comdist pour beta MPD

PhyloSor <- picante::phylosor(t(ps_sub@otu_table), ps_sub@phy_tree)

BetaMPD <- picante::comdist(sqrt(t(ps_sub@otu_table)), cophenetic(ps_sub@phy_tree), T)

#BetaMNTD <- picante::comdistnt(sqrt(Data_PhyloDiv_Peat$data_otu), cophenetic(Data_PhyloDiv_Peat$tree), T)


# NMDS sur le beta phylo

mds <- vegan::metaMDS(BetaMPD)

df_mds <- data.frame(mds$points, ps_sub@sam_data)

# avec Habitats & PH

ggplot(df_mds, aes(MDS1, MDS2, color = HAB, size=PH)) + geom_point() + theme_bw() +
  scale_size_binned(range = c(0.1, 7), name="pH") + scale_colour_brewer(palette = "Set1", name="Habitats")

# avec Campagnes & PH

ggplot(df_mds, aes(MDS1, MDS2, color = CAMP, size=PH)) + geom_point() + theme_bw() +
  scale_size_binned(range = c(0.1, 7), name="pH") + scale_colour_brewer(palette = "Dark2", name="Campagnes")

######################## Analyses en modèles nuls  ######################

# Tester les distances entre communautés à faible ph et fort ph. Hypotheses:

# 1) les comm  ph <  sont phylogenetiquement distantes des comm ph > du au filtre env.

# 2) les comm ph < sont plus proche phylogenetiquement que les comm ph > du au filtre env.

df_mds$PH_categ <- ifelse(df_mds$PH < 5.7, "LOW", "HIGH")

vegan::meandist(BetaMPD, df_mds$PH_categ)

ggplot(df_mds, aes(MDS1, MDS2, color = PH_categ, size=PH)) + geom_point() + theme_bw()

# modele nul


#list_PhyloSor_rd <- list()

list_BetaMPD_rd <- list()

#list_BetaMNTD_rd <- list()

for (i in 1:Nrep)
{
  
  #rdS <- picante::phylosor(Data_PhyloDiv_Peat$data_otu, picante::tipShuffle(Data_PhyloDiv_Peat$tree))
  
  rdB <- picante::comdist(sqrt(t(ps_sub@otu_table)), cophenetic(picante::tipShuffle(ps_sub@phy_tree)), T)
  
  #rdBn <- picante::comdistnt(sqrt(Data_PhyloDiv_Peat$data_otu), cophenetic(picante::tipShuffle(Data_PhyloDiv_Peat$tree)), T)
  
  #list_PhyloSor_rd[[i]] <- as.matrix(rdS)
  
  list_BetaMPD_rd[[i]] <- as.matrix(rdB)
  
  #list_BetaMNTD_rd[[i]] <- as.matrix(rdBn)
  
  print(i)
}


#ses.phylosor <- as.dist((as.matrix(PhyloSor) - apply(simplify2array(list_PhyloSor_rd), c(1:2), mean))/apply(simplify2array(list_PhyloSor_rd), c(1:2), sd))

ses.betaMPD <- as.dist((as.matrix(BetaMPD) - apply(simplify2array(list_BetaMPD_rd), c(1:2), mean))/apply(simplify2array(list_BetaMPD_rd), c(1:2), sd))

#ses.betaMNTD <- as.dist((as.matrix(BetaMNTD) - apply(simplify2array(list_BetaMNTD_rd), c(1:2), mean))/apply(simplify2array(list_BetaMNTD_rd), c(1:2), sd))


#vegan::meandist(ses.phylosor, df_mds$PH_categ)

#vegan::meandist(ses.betaMPD, df_mds$PH_categ)

#vegan::meandist(ses.betaMNTD, df_mds$PH_categ)


# on va faire un graphique avec les distances SES beta MPD et les distances en valeur de pH, 
# accompagné d'un test de Mantel 

#vegan::mantel(dist(Data_PhyloDiv_Peat$data_env$PH), ses.phylosor)

#plot(dist(Data_PhyloDiv_Peat$data_env$PH), ses.phylosor)


vegan::mantel(dist(ps_sub@sam_data$PH), ses.betaMPD)

plot(dist(ps_sub@sam_data$PH), ses.betaMPD)


#vegan::mantel(dist(Data_PhyloDiv_Peat$data_env$PH), ses.betaMNTD)

#plot(dist(Data_PhyloDiv_Peat$data_env$PH), ses.betaMNTD)

#ses.PhyloSor = ses.phylosor%>%as.vector, 
#ses.BetaMNTD = ses.betaMNTD%>%as.vector, 

df.graph.ses.beta <- data.frame(ses.BetaMPD = ses.betaMPD%>%as.vector, 
                                dist.ph = dist(ps_sub@sam_data$PH)%>%as.vector)


df.graph.ses.beta %>% mutate(pv = ifelse(ses.BetaMPD < -1.96 | ses.BetaMPD > 1.96, "red", "green4")) %>%
  ggplot(aes(x = dist.ph, y= ses.BetaMPD, color = pv))+
  geom_point()+
  scale_color_identity() + geom_smooth(method="loess", se=T, color="black") + 
  theme_bw() + labs(x="Distance pH", y = "SES Beta MPD") +
  geom_hline(yintercept = 0, lty=2, color="black")



#df.graph.ses.beta %>% mutate(pv = ifelse(ses.PhyloSor < -1.96 | ses.PhyloSor > 1.96, "red", "green4")) %>%
#  ggplot(aes(x = dist.ph, y= ses.PhyloSor, color = pv))+
#  geom_point()+
#  scale_color_identity() + geom_smooth(method="loess", se=T, color="black") + 
#  theme_bw() + labs(x="Distance pH", y = "SES Beta PhyloSor") +
#  geom_hline(yintercept = 0, lty=2, color="black")





 

###################################################################################
###################################################################################
###################################################################################
###################################################################################




