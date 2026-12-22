# File name:      misc_plasmid_culture_plots.R
# Author:         Emily Benedict, ebenedict@wustl.edu
# Description:    This script generates non-tree and non-plasmid figures

# loading packages
library(readxl)
library(dplyr)
library(tidyverse)
library(reshape2)
library(ggplot2)
library(NatParksPalettes)
library(RColorBrewer)
library(lubridate)
library(kableExtra)
library(ggpubr)
library(qgraph)
library(KEGGREST)

# reading in colors
colors = data.frame(read_excel('./notes/p4_colors.xlsx'), stringsAsFactors = F)

#### making cultured sample barplot faceted by antibiotic exposure group - Figure 3C ####
fig3c_data = read.csv('./Manuscript/2026Revisions/source_data/Fig3/Figure3C.csv', stringsAsFactors = F)
#pdf(paste0('./figures/',Sys.Date(),'_Figure3C.pdf'), width = 14, height = 9)
ggplot(fig3c_data, aes(x = factor(genus, levels = c('Enterococcus','Klebsiella','Escherichia','Staphylococcus','Enterobacter','Unidentified')), 
                         fill = simplified_mash_call))+
  geom_bar(stat = 'count')+
  facet_wrap(~abx_group, scales = 'free_y')+
  geom_text(
    aes(label = after_stat(count)),  # Label by MLST
    stat = "count",
    position = position_stack(vjust = 0.5),  # Place text in the middle of each segment
    color = "grey85", size = 5  # Adjust label size and color
  )+
  scale_fill_manual(values = mash_colors, breaks = names(mash_colors))+
  theme_bw()+
  labs(x = 'Genus', y = 'Count of isolates', fill = 'Taxa')+
  theme(strip.text = element_text(size = 14, face = 'bold'), axis.text = element_text(size = 12, face = 'bold'),
        axis.text.x = element_text(angle = 90), axis.title = element_text(size = 14, face = 'bold'),
        title = element_text(size = 14, face = 'bold'), legend.position = 'none',
        plot.margin = margin(19,19,19))+
  ggtitle('Cross-sectional cultured isolates')
#dev.off()

#### making cultured sample barplot faceted by NICU location - Supplementary Figure 9A ####
figs9a_data = read.csv('./Manuscript/2026Revisions/source_data/FigS9/SupplementaryFigure9A.csv', stringsAsFactors = F)
#pdf(paste0('./figures/',Sys.Date(),'_SupplementaryFigure9A.pdf'), width = 14, height = 9)
ggplot(figs9a_data, aes(x = factor(genus, levels = c('Enterococcus','Klebsiella','Escherichia','Staphylococcus','Enterobacter','Unidentified')), 
                         fill = simplified_mash_call))+
  geom_bar(stat = 'count')+
  facet_wrap(~factor(Site, levels = c('MO','OK','KY')), scales = 'free_y')+
  geom_text(
    aes(label = after_stat(count)),  # Label by MLST
    stat = "count",
    position = position_stack(vjust = 0.5),  # Place text in the middle of each segment
    color = "grey85", size = 5  # Adjust label size and color
  )+
  scale_fill_manual(values = mash_colors, breaks = names(mash_colors))+
  theme_bw()+
  labs(x = 'Genus', y = 'Count of isolates', fill = 'Taxa')+
  theme(strip.text = element_text(size = 14, face = 'bold'), axis.text = element_text(size = 12, face = 'bold'),
        axis.text.x = element_text(angle = 90), axis.title = element_text(size = 14, face = 'bold'),
        title = element_text(size = 14, face = 'bold'), legend.position = 'none',
        plot.margin = margin(19,19,19))+
  ggtitle('Cross-sectional cultured isolates')
#dev.off()

#### making cross-sectional cohort MetaPhlAn plot averaged by antibiotic exposure group - Figure 3B ####
fig3b_data = read.csv('./Manuscript/2026Revisions/source_data/Fig3/Figure3B.csv', stringsAsFactors = F)

#pdf(paste0('./figures/', Sys.Date(),'_Figure3B.pdf'), width = 9, height = 7)
ggplot(fig3b_data, aes(x = abx_group, y = group_avg, fill = 
                            factor(variable, levels = c('Enterobacter sp.','Enterococcus faecalis','Enterococcus faecium','Enterococcus sp.',
                                                        'Escherichia coli','Klebsiella pneumoniae','Klebsiella sp.','Staphylococcus aureus',
                                                        'Staphylococcus epidermidis','Staphylococcus sp.','Non-target taxa'))))+
  geom_bar(position = 'stack', stat = 'identity')+
  labs(fill = 'Species', y = 'MetaPhlAn3 abundance results', x = 'Antibiotic exposure group')+
  theme_bw()+
  scale_y_continuous(expand = c(0, 0), limits = c(0,100.05))+
  scale_fill_manual(values = mash_colors)+
  theme(axis.text.x = element_text(size = 14),
        title = element_text(size = 16, face = 'bold'), legend.text = element_text(size = 12),
        strip.text = element_text(size = 14, face = 'bold'))+
  ggtitle('MetaPhlAn3 results for p4 cohort')
#dev.off()

#### making AMRFinder ARGs per sample plots - Supplementary Figure 9A-E ####
abx_colors = colors$Hex[colors$Category == 'Abx cohort']
names(abx_colors) = colors$Name[colors$Category == 'Abx cohort']

figs9d_data = read.csv('./Manuscript/2026Revisions/source_data/FigS9/SupplementaryFigure9D.csv', stringsAsFactors = F)
#pdf(paste0('./figures/', Sys.Date(),'_SupplementaryFigure9D.pdf'), width = 9, height = 6)
ggplot(figs9d_data, aes(x = abx_group, y = chrom_args, fill = abx_group))+
  geom_boxplot(alpha = 0.8,outliers = F, color = 'grey10')+
  geom_point(position = position_jitterdodge(jitter.width = 0.2), aes(group = abx_group), size = 2, color = 'grey10')+
  labs(fill = 'Antibiotic exposure',color = 'Antibiotic exposure', y = 'Number of unique ARGs per isolate', x = 'Antibiotic exposure')+
  theme_bw()+
  scale_fill_manual(values = abx_colors, breaks = names(abx_colors))+
  theme(axis.text.x = element_text(size = 14), axis.ticks = element_blank(),
        title = element_text(size = 16, face = 'bold'), legend.text = element_text(size = 12),
        strip.text = element_text(size = 14, face = 'italic'))+
  ggtitle('Number of unique ARGs per isolate on chromosome')
#dev.off()

figs9f_data = read.csv('./Manuscript/2026Revisions/source_data/FigS9/SupplementaryFigure9F.csv', stringsAsFactors = F)
#pdf(paste0('./figures/', Sys.Date(),'_SupplementaryFigure9F.pdf'), width = 9, height = 6)
ggplot(figs9f_data, aes(x = abx_group, y = plasmid_args, fill = abx_group))+
  geom_boxplot(alpha = 0.8,outliers = F, color = 'grey10')+
  geom_point(position = position_jitterdodge(jitter.width = 0.2), aes(group = abx_group), size = 2, color = 'grey10')+
  labs(fill = 'Antibiotic exposure',color = 'Antibiotic exposure', y = 'Number of unique ARGs per isolate', x = 'Antibiotic exposure')+
  theme_bw()+
  scale_fill_manual(values = abx_colors, breaks = names(abx_colors))+
  theme(axis.text.x = element_text(size = 14), axis.ticks = element_blank(),
        title = element_text(size = 16, face = 'bold'), legend.text = element_text(size = 12),
        strip.text = element_text(size = 14, face = 'italic'))+
  ggtitle('Number of unique ARGs per isolate on plasmids')
#dev.off()

genus_colors = colors$Hex[colors$Category == 'genus']
names(genus_colors) = colors$Name[colors$Category == 'genus']

figs9g_data = read.csv('./Manuscript/2026Revisions/source_data/FigS9/SupplementaryFigure9G.csv', stringsAsFactors = F)
#pdf(paste0('./figures/', Sys.Date(),'_SupplementaryFigure9G.pdf'), width = 12, height = 12)
ggplot(figs9g_data, aes(x = Class, fill = genus, color = genus))+
  geom_histogram(stat = 'count', alpha = 0.9)+
  facet_wrap(~abx_group, ncol = 1, scales = 'free_y')+
  labs(fill = 'Genus', color = 'Genus',y = 'Count', x = 'Resistance classes')+
  theme_bw()+
  scale_fill_manual(values = genus_colors, breaks = names(genus_colors))+
  scale_color_manual(values = genus_colors, breaks = names(genus_colors))+
  theme(axis.text.x = element_text(size = 14, angle = 45), axis.ticks = element_blank(),
        title = element_text(size = 16, face = 'bold'), legend.text = element_text(size = 12),
        strip.text = element_text(size = 14, face = 'bold'))+
  ggtitle('Classes of plasmid-encoded ARGs')
#dev.off()

figs9e_data = read.csv('./Manuscript/2026Revisions/source_data/FigS9/SupplementaryFigure9E.csv', stringsAsFactors = F)
#pdf(paste0('./figures/', Sys.Date(),'_chromARGs_by_class_and_taxa_histograms.pdf'), width = 12, height = 12)
ggplot(figs9e_data, aes(x = Class, fill = genus, color = genus))+
  geom_histogram(stat = 'count', alpha = 0.8)+
  facet_wrap(~abx_group, ncol = 1, scales = 'free_y')+
  labs(fill = 'Genus', color = 'Genus',y = 'ARG count', x = 'Resistance classes')+
  theme_bw()+
  scale_fill_manual(values = genus_colors, breaks = names(genus_colors))+
  scale_color_manual(values = genus_colors, breaks = names(genus_colors))+
  theme(axis.text.x = element_text(size = 14, angle = 45), axis.ticks = element_blank(),
        title = element_text(size = 16, face = 'bold'), legend.text = element_text(size = 12),
        strip.text = element_text(size = 14, face = 'italic'))+
  ggtitle('Classes of chromosome-encoded ARGs')
#dev.off()


#### making antibiotic exposure by day of life plot - Supplementary Figure 1A ####
figs1a_data = read.csv('./Manuscript/2026Revisions/source_data/FigS1/SupplementaryFigure1A.csv', stringsAsFactors = F)
#pdf(paste0('./figures/', Sys.Date(),'_SupplementaryFigure1A.pdf'), width = 10, height = 10)
ggplot(figs1a_data, aes(x = DOL, fill = abx_group_updated, color = abx_group_updated))+
  geom_histogram(stat = 'count', alpha = 0.6)+
  labs(fill = 'Antibiotic exposure group',color = 'Antibiotic exposure group', y = 'Number of samples with recent antibiotic exposure', x = 'Day of life')+
  theme_bw()+
  scale_fill_manual(values = abx_colors, breaks = names(abx_colors))+
  scale_color_manual(values = abx_colors, breaks = names(abx_colors))+
  theme(axis.text.x = element_text(size = 12),
        title = element_text(size = 16, face = 'bold'), legend.text = element_text(size = 12))
#dev.off()
