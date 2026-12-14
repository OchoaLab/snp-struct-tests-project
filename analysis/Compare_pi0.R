rm(list=ls())
setwd("~/popdiff/analysis/")
require(ggplot2)
library(grid)
library(tibble)

library(qqman)
library(genio)
library(tidyverse)

source("functions/pi0est_mod.R")

subdatadir <- file.path("data","subpopulation_autok")
subfigdir <- file.path("figures","subpopulation_autok")
suboutdir <- file.path("outputs","subpopulation_autok")

dataset = "HO"
load(file.path(dataset,suboutdir,paste0("HO_subpopulation_pi0s.Rdata")))
pi0s$data <- dataset
pi0sHO <- pi0s

dataset = "HGDP"
load(file.path(dataset,suboutdir,paste0("HGDP_subpopulation_pi0s.Rdata")))
pi0s$data <- dataset
pi0sHGDP <- pi0s

dataset = "TGP"
load(file.path("TGP",suboutdir,paste0("TGP_subpopulation_pi0s.Rdata")))
pi0s$data <- dataset
pi0sTGP <- pi0s

pi0s <- rbind(pi0sHO,pi0sHGDP,pi0sTGP)
pi0s <- pi0s[complete.cases(pi0s),]

p<- ggplot(data=pi0s, aes(x=n, y=pi0, color=data)) + geom_point() + theme_bw() + xlab("Number of samples (n)") + ylab("Estimated proportion of unstructured SNPs (pi0)") 
ggsave("pi0_n.png", width=6, height=5)


# pi0 barplot for all subpops
pi0s <- pi0s %>%
  arrange(data, desc(pi0))  # Sort by data first, then by descending pi0 values

pop_order <- pi0s %>%
  group_by(data) %>%
  arrange(data, desc(pi0)) %>%
  pull(pops)

pi0s$pops <- factor(pi0s$pops, levels = unique(pop_order))

ggplot(pi0s, aes(x=pops, y=pi0, fill=data)) +
  geom_bar(stat="identity", position="dodge") +
  labs(title="", x="Subpopulation", y=expression('Estimated ' * pi[0])) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_y_continuous(limits = c(0, .81)) +
  facet_grid(~ data, scales = "free_x", space = "free_x") +
  theme(panel.spacing = unit(0.1, "lines"),
        strip.background = element_rect(fill = "lightgrey"),
        strip.text = element_text(face = "bold"),
        legend.position="none") 
ggsave("pi0_subpops.pdf", width=8, height=5)
