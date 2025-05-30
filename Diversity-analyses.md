# Diversity analyses 

The following diversity analyses were performed using public scripts of the EMBL computational web apps available [here](https://shiny-portal.embl.de/shinyapps/).

## Alfa diversity

1. Visualizing alfa diversity indices for each treatment:
```
plot_richness(psn, x = "Treatment", title = "", measures = c("Observed", "Shannon", "Simpson")) +
  geom_boxplot(aes(fill = Treatment)) +
  scale_fill_manual(values = c("Control" = "#3B6790", "Fire" = "#8A784E")) +
  theme_bw()
```
![Alfa](https://github.com/Yef05/Images/blob/main/Alfa_diversity.png)

2. Statistical analyses
```
# Estimate diversity indices
richness_dataes <- estimate_richness(psnona, measures = c("Observed", "Shannon", "Simpson"))
richness_dataes$Treatment <- sample_data(psnona)$Treatment
# Normality test
by(richness_dataes$Observed, richness_dataes$Treatment, shapiro.test)
by(richness_dataes$Shannon, richness_dataes$Treatment, shapiro.test)
by(richness_dataes$Simpson, richness_dataes$Treatment, shapiro.test)
# Homogeneity test
var.test(Observed ~ Treatment, data = richness_data)
var.test(Shannon ~ Treatment, data = richness_data)
var.test(Simpson ~ Treatment, data = richness_data)
# t test
t.test(Observed ~ Treatment, data = richness_data, var.equal = FALSE)
t.test(Shannon ~ Treatment, data = richness_data, var.equal = FALSE)
t.test(Simpson ~ Treatment, data = richness_data, var.equal = FALSE)
```

## Beta diversity
3. Computing beta diversity using various methods to calculate distance, and perform principle components analysis ploting the first two axes.
```
# Bray-Curtis distance matrix
bray_dist <- phyloseq::distance(psnona, method = "bray")
bray_ord <- ordinate(psnona, method = "MDS", distance = bray_dist)
bray_plot <- plot_ordination(psnona, bray_ord, color = "Treatment") +
  ggtitle("Bray-Curtis") +
  theme(aspect.ratio = 1)+
  geom_point(size=3, alpha=0.5)+
  stat_ellipse(level=0.95, type="norm", geom="polygon", alpha=0, aes(color=Treatment))+
  theme_bw() +
  scale_color_manual(values=c("#3B6790", "#8A784E")) +
  labs(color = "Treatment")
# Jaccard distance matrix
jaccard_dist <- phyloseq::distance(psnona, method = "jaccard")
bray_ord <- ordinate(psnona, method = "MDS", distance = bray_dist)
jaccard_plot <- plot_ordination(psnona, bray_ord, color = "Treatment") +
  ggtitle("Jaccard") +
  theme(aspect.ratio = 1)+
  geom_point(size=3, alpha=0.5)+
  stat_ellipse(level=0.95, type="norm", geom="polygon", alpha=0, aes(color=Treatment))+
  theme_bw() +
  scale_color_manual(values=c("#3B6790", "#8A784E")) +
  labs(color = "Treatment")
  #Showing both plots
  plot_grid(bray_plot, jaccard_plot, labels = c("a)", "b)"), ncol = 2)
  ```

  ![Beta](https://github.com/Yef05/Images/blob/main/beta.png)
4. Statistical analyses
```
#to test the location effect (null hypothesis of no difference in composition between groups) we use a permanova.
metadata = data.frame(sample_data(psnona))
adonis2(bray_dist ~ Treatment, data = metadata, perm=1e3)
#Adonis assumes there is homogeneity of dispersion among groups
bd = betadisper(bray_dist, metadata$'Treatment')
anova(bd)
```

## Community profile visualization

5. Visualise the taxonomic profile in barplots:
```
#By Phylum
ps.ph = tax_glom(ps, taxrank="Phylum", NArm=TRUE)
taxa_dfph <- as.data.frame(tax_table(ps.ph))
taxa_sums_vecph <- taxa_sums(ps.ph)
genus_sumsph <- tapply(taxa_sums_vecph, taxa_dfph$Phylum, sum, na.rm=TRUE)
top10_generaph <- names(sort(genus_sumsph, decreasing = TRUE))[1:10]
taxa_to_keepph <- taxa_dfph$Phylum %in% top10_generaph
psej.top10_genusph <- prune_taxa(taxa_to_keepph, ps.ph)
psej.top10genusph <- transform_sample_counts(psej.top10genusph, function(x) x / sum(x))
#Plot
color <- c("#E7EFC7", "#AEC8A4","#8A784E","#5A827E","#3B6790","#4F959D","#9DC08B","#F1F0E9","#6F826A","#A6CDC6","#608BC1")
phylum <- plot_bar(psej.top10genusph, x = "Sample", fill = "Phylum") +
  geom_bar(stat = "identity") +
  facet_wrap(~Treatment, scales = "free_x") +
  theme_bw() +
  scale_fill_manual(values = color)
phylum
#By Genus
taxa_df <- as.data.frame(tax_table(ps))
taxa_sums_vec<- taxa_sums(ps)
genus_sums <- tapply(taxa_sums_vec, taxa_df$Genus, sum, na.rm=TRUE)
top10_genera <- names(sort(genus_sums, decreasing = TRUE))[1:10]
taxa_to_keep <- taxa_df$Genus %in% top10_genera
psej.top10genus <- prune_taxa(taxa_to_keep, ps)
psej.top10genus <- transform_sample_counts(psej.top10genus, function(x) x / sum(x))
#Plot
genus<- plot_bar(psej.top10genus, x = "Sample", fill = "Genus") +
  geom_bar(stat = "identity", color = NA) +
  facet_wrap(~Treatment, scales = "free_x") +
  theme_bw() +
  scale_fill_manual(values = color)
genus
#Showing both plots
library(cowplot)
plot_grid(phylum,genus, labels = c("a)", "b)"), ncol = 2)
```
![Abundance](https://github.com/Yef05/Images/blob/main/Community%20profile.png)

## Differentially abundant taxa

6. Calling the needed libraries
```
library(SIAMCAT)
```

7. Association testing
```
#For Phylum category
relab_psph = transform_sample_counts(ps.ph, function(x) x/sum(x))
psglomph = tax_glom(relab_psph, "Phylum")
#For Genus category
relab_ps = transform_sample_counts(ps, function(x) x/sum(x))
psglom = tax_glom(relab_ps, "Genus")
```

8. Creating the SIAMCAT object.
```
#For the Phylum category
# Creating a siamcat label
sc_labelph = create.label(meta=sample_data(psglomph), label='Treatment', case='Control')
# Creating the siamcat object
siamcat_objph = siamcat(phyloseq=psglomph, label=sc_labelph)
#Filtering low-abundant features by abundance (threshold=0.001) and prevalence (threshold=0.05).
siamcat_objph = filter.features(siamcat_objph, filter.method='abundance', cutoff=1e-03)
siamcat_objph = filter.features(siamcat_objph, filter.method='prevalence', cutoff=0.05, feature.type='filtered')
#Computing differentially abundant taxa on filtered object. The function computes for each species the significance using a non-parametric Wilcoxon test and different effect sizes for the association (e.g. AUC or fold change).
options(repr.plot.width=12, repr.plot.height=7)
siamcat_objph = check.associations(siamcat_objph)
association.plot(siamcat_objph, panels=c("fc", "prevalence"), prompt = FALSE, verbose = 0)
```
![Phylum](https://github.com/Yef05/Images/blob/main/phylumabundance.png)
```
#For the Genus category
# Creating a siamcat label
sc_label = create.label(meta=sample_data(psglom), label='Treatment', case='Control')
# Creating the siamcat object
siamcat_obj = siamcat(phyloseq=psglom, label=sc_label)
#Filtering low-abundant features by abundance (threshold=0.001) and prevalence (threshold=0.05).
siamcat_obj = filter.features(siamcat_obj, filter.method='abundance', cutoff=1e-03)
siamcat_obj = filter.features(siamcat_obj, filter.method='prevalence', cutoff=0.05, feature.type='filtered')
#Computing differentially abundant taxa on filtered object. The function computes for each species the significance using a non-parametric Wilcoxon test and different effect sizes for the association (e.g. AUC or fold change).
options(repr.plot.width=12, repr.plot.height=7)
siamcat_obj = check.associations(siamcat_obj)
association.plot(siamcat_obj, panels=c("fc", "prevalence"), prompt = FALSE, verbose = 0)
```
![Genus](https://github.com/Yef05/Images/blob/main/genusabundance.png)
