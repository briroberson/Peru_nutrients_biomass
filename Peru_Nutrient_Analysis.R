library(ggplot2)
library(vegan)
library(tidyverse)
library(doBy)
library(patchwork)


#load in nutrient data
nutrient<- read.csv("Peru_Nutrient.csv")

theme<-theme(plot.title = element_text(size = 16, hjust = 0.5),
             axis.title.y = element_text(face="bold", size = 18), 
             axis.text.x = element_text(size = 16),
             axis.text.y = element_text(size = 16),
             axis.title.x = element_text(size = 18, face = "bold",color = "black"),
             plot.margin = unit(c(0.1,0.1,0,0.1),"cm") ,
             strip.text = element_text(face = "bold", size = 16), 
            legend.position = "none")



########## LIA----

#filter for just lia and remove na
nut_LIA<- nutrient[c(1:4,6:8,11:13),]

#make data wide
wide_LIA<-pivot_wider(names_from='Type', values_from=c('mass_N','mol_N','Mass_C','mol_C','d15N','d13C','CN_Ratio'), data=nut_LIA)

#normality test on the difference between columns
shapiro.test(wide_LIA$mol_N_control-wide_LIA$mol_N_latrine)
shapiro.test(wide_LIA$mol_C_control-wide_LIA$mol_C_latrine)
shapiro.test(wide_LIA$d15N_control-wide_LIA$d15N_latrine)
shapiro.test(wide_LIA$d13C_control-wide_LIA$d13C_latrine)
shapiro.test(wide_LIA$CN_Ratio_control-wide_LIA$CN_Ratio_latrine)

#run paired ttest for control and latrine
t_NL<- t.test(Pair(mol_N_control,mol_N_latrine)~1, data=wide_LIA)
t_CL<- t.test(Pair(mol_C_control,mol_C_latrine)~1, data=wide_LIA)
t_d15L<- t.test(Pair(d15N_control,d15N_latrine)~1, data=wide_LIA) #not different
t_d13L<- t.test(Pair(d13C_control,d13C_latrine)~1, data=wide_LIA)
t_CNL<- t.test(Pair(CN_Ratio_control,CN_Ratio_latrine)~1, data=wide_LIA) #not different

#extract significance for plotting
LIA_tests <- list(
  N = t_NL,
  C = t_CL,
  d15N = t_d15L,
  d13C = t_d13L,
  CN = t_CNL)

p_to_star <- function(p) {
  dplyr::case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ "ns")}

LIA_sig_table <- data.frame(
  variable = names(LIA_tests),
  p.value = sapply(LIA_tests, \(x) x$p.value))

LIA_sig_table$stars <- p_to_star(LIA_sig_table$p.value)

#plots
molN_stats <- summaryBy(mol_N ~ Type , nut_LIA, FUN = c(mean))

n_lia <- ggplot(nut_LIA, aes(x=Type, y=mol_N, color=Type, group=Type))+
  geom_point(size=3)+
  geom_point(data=molN_stats, aes(x = Type, y = mol_N.mean, color=Type), size=5, alpha=.5) +
  stat_summary(aes(x=Type, y=mol_N), geom="errorbar", fun.data="mean_se",
                 fun.args=list(mult=1), size=1, width=.4) +
 scale_color_manual(values=c('cyan3','purple3'))+ 
  labs(
    x = NULL,
    y = "mols Nitrogen (LIA)") +
  theme_bw()+
  theme(
    plot.title = element_text(size = 16, hjust = 0.5),
    axis.title.y = element_text(face="bold", size = 18), 
    axis.text.y = element_text(size = 16),
    axis.title.x = element_text(size = 18, face = "bold",color = "black"),
    axis.text.x=element_text(size=16),
    legend.position = "none",
    plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))

molC_stats <- summaryBy(mol_C ~ Type , nut_LIA, FUN = c(mean))

c_lia <- ggplot(nut_LIA, aes(x=Type, y=mol_C, color=Type, group=Type))+
  geom_point(size=3)+
  geom_point(data=molC_stats, aes(x = Type, y = mol_C.mean, color=Type), size=5, alpha=.5) +
  stat_summary(aes(x=Type, y=mol_C), geom="errorbar", fun.data="mean_se",
               fun.args=list(mult=1), size=1, width=.4) +
  scale_color_manual(values=c('cyan3','purple3'))+ 
  labs(
    x = NULL,
    y = "mols Carbon (LIA)") +
  theme_bw()+
  theme(
    plot.title = element_text(size = 16, hjust = 0.5),
    axis.title.y = element_text(face="bold", size = 18), 
    axis.text.y = element_text(size = 16),
    axis.title.x = element_text(size = 18, face = "bold",color = "black"),
    axis.text.x=element_text(size=16),
    legend.position = "none", 
    plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))

d13C_stats <- summaryBy(d13C ~ Type , nut_LIA, FUN = c(mean))

d13c_lia <- ggplot(nut_LIA, aes(x=Type, y=d13C, color=Type, group=Type))+
  geom_point(size=3)+
  geom_point(data=d13C_stats, aes(x = Type, y = d13C.mean, color=Type), size=5, alpha=.5) +
  stat_summary(aes(x=Type, y=d13C), geom="errorbar", fun.data="mean_se",
               fun.args=list(mult=1), size=1, width=.4) +
  scale_color_manual(values=c('cyan3','purple3'))+ 
  labs(
    x = NULL,
    y = "mols 𝝳13C (LIA)") +
  theme_bw()+
  theme(
    plot.title = element_text(size = 16, hjust = 0.5),
    axis.title.y = element_text(face="bold", size = 18), 
    axis.text.y = element_text(size = 16),
    axis.title.x = element_text(size = 18, face = "bold",color = "black"),
    axis.text.x=element_text(size=16),
    legend.position = "none",
    plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))

############ RGM----
#filter for just rgm
nut_RGM<- nutrient[14:27,1:10]

#make data wide
wide_RGM<-pivot_wider(names_from='Type', values_from=c('mass_N','mol_N','Mass_C','mol_C','d15N','d13C','CN_Ratio'), data=nut_RGM)

#normality test on the difference between columns
shapiro.test(wide_RGM$mol_N_control-wide_RGM$mol_N_latrine)
shapiro.test(wide_RGM$mol_C_control-wide_RGM$mol_C_latrine)
shapiro.test(wide_RGM$d15N_control-wide_RGM$d15N_latrine)
shapiro.test(wide_RGM$d13C_control-wide_RGM$d13C_latrine) #not normal
shapiro.test(wide_RGM$CN_Ratio_control-wide_RGM$CN_Ratio_latrine)

qqnorm(wide_RGM$d13C_control-wide_RGM$d13C_latrine)

#run paired ttest for control and latrine
t_N <- t.test(Pair(mol_N_control,mol_N_latrine)~1, data=wide_RGM)
t_C <- t.test(Pair(mol_C_control,mol_C_latrine)~1, data=wide_RGM)
t_d15 <- t.test(Pair(d15N_control,d15N_latrine)~1, data=wide_RGM) #not different
# t.test(Pair(d13C_control,d13C_latrine)~1, data=wide_RGM) # p= .05124, but not normal
t_CN <- t.test(Pair(CN_Ratio_control,CN_Ratio_latrine)~1, data=wide_RGM) 

RGM_d13C_c<- wide_RGM$d13C_control
RGM_d13C_l<- wide_RGM$d13C_latrine
t_d13 <- wilcox.test(RGM_d13C_c, RGM_d13C_l, paired=T) # not different

#extract significance for plotting
RGM_tests <- list(
  N = t_N,
  C = t_C,
  d15N = t_d15,
  d13C = t_d13,
  CN = t_CN)

p_to_star <- function(p) {
  dplyr::case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ "ns")}

RGM_sig_table <- data.frame(
  variable = names(RGM_tests),
  p.value = sapply(RGM_tests, \(x) x$p.value))

RGM_sig_table$stars <- p_to_star(RGM_sig_table$p.value)



#plots
RGM_molN_stats <- summaryBy(mol_N ~ Type , nut_RGM, FUN = c(mean))

n_rgm <- ggplot(nut_RGM, aes(x=Type, y=mol_N, color=Type, group=Type))+
  geom_point(size=3)+
  geom_point(data=RGM_molN_stats, aes(x = Type, y = mol_N.mean, color=Type), size=5, alpha=.5) +
  stat_summary(aes(x=Type, y=mol_N), geom="errorbar", fun.data="mean_se",
               fun.args=list(mult=1), size=1, width=.4) +
  scale_color_manual(values=c('cyan3','purple3'))+ 
  labs(
    x = NULL,
    y = "mols Nitrogent (RGM)") +
  theme_bw()+
  theme(
    plot.title = element_text(size = 16, hjust = 0.5),
    axis.title.y = element_text(face="bold", size = 18), 
    axis.text.y = element_text(size = 16),
    axis.title.x = element_text(size = 18, face = "bold",color = "black"),
    axis.text.x=element_text(size=16),
    legend.position = "none", 
    plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))

RGM_molC_stats <- summaryBy(mol_C ~ Type , nut_RGM, FUN = c(mean))

c_rgm <- ggplot(nut_RGM, aes(x=Type, y=mol_C, color=Type, group=Type))+
  geom_point(size=3)+
  geom_point(data=RGM_molC_stats, aes(x = Type, y = mol_C.mean, color=Type), size=5, alpha=.5) +
  stat_summary(aes(x=Type, y=mol_C), geom="errorbar", fun.data="mean_se",
               fun.args=list(mult=1), size=1, width=.4) +
  scale_color_manual(values=c('cyan3','purple3'))+ 
  theme_bw()+
  labs(
    x = NULL,
    y = "mols Carbon (RGM)") +
  theme(
    plot.title = element_text(size = 16, hjust = 0.5),
    axis.title.y = element_text(face="bold", size = 18), 
    axis.text.y = element_text(size = 16),
    axis.title.x = element_text(size = 18, face = "bold",color = "black"),
    axis.text.x=element_text(size=16),
    legend.position = "none", 
    plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))

RGM_CN_stats <- summaryBy(CN_Ratio ~ Type , nut_RGM, FUN = c(mean))

cn_rgm <- ggplot(nut_RGM, aes(x=Type, y=CN_Ratio, color=Type, group=Type))+
  geom_point(size=3)+
  geom_point(data=RGM_CN_stats, aes(x = Type, y = CN_Ratio.mean, color=Type), size=5, alpha=.5) +
  stat_summary(aes(x=Type, y=CN_Ratio), geom="errorbar", fun.data="mean_se",
               fun.args=list(mult=1), size=1, width=.4) +
  scale_color_manual(values=c('cyan3','purple3'))+ 
  labs(
    x = NULL,
    y = "C:N ratio (RGM)") +
  theme_bw()+
  theme(
    plot.title = element_text(size = 16, hjust = 0.5),
    axis.title.y = element_text(face="bold", size = 18), 
    axis.text.y = element_text(size = 16),
    axis.title.x = element_text(size = 18, face = "bold",color = "black"),
    axis.text.x=element_text(size=16),
    plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))



#####plot both soil types----

nutrient_plot <- nutrient[-c(5, 9, 10), ] # remove nas

#significance annotations 
RGM_sig_table$soilAge <- "rgm"
LIA_sig_table$soilAge <- "lia"
sig_table <- rbind(RGM_sig_table, LIA_sig_table)
sig_table$x <- 1.5
sig_table$y <- Inf



#mol C
RGM_C_mean<- data.frame(soilAge=c('rgm','rgm'), Type=c('control', 'latrine'), mol_C=c(231.7143, 26869))
LIA_C_mean<-data.frame(soilAge=c('lia','lia'), Type=c('control', 'latrine'), mol_C=c(6805.8, 28181.8))

both_c <- ggplot(nutrient_plot, aes(x=Type, y=mol_C, color=Type, group=Type))+
  geom_jitter(width=0.07, height=0, size=3, alpha=.4)+
  geom_point(data=RGM_C_mean, aes(x = Type, y = mol_C, color=Type), size=7, alpha=1) +
  geom_point(data=LIA_C_mean, aes(x = Type, y = mol_C, color=Type), size=7, alpha=1) +
  stat_summary(aes(x=Type, y=mol_C), geom="errorbar", fun.data="mean_se",
               fun.args=list(mult=1), size=1, width=.4) +
  scale_color_manual(values=c('cyan3','#9C6EB0'))+ 
  theme_bw()+
  scale_x_discrete(labels = c(
    "control" = "Reference",
    "latrine" = "Latrine")) +
  labs(
    x = NULL,
    y = "Carbon (µmol/g)", 
    tag = "(a)") +
  facet_wrap(~soilAge, labeller = labeller(soilAge = c(
    "rgm" = "RGM", "lia" = "LIA"))) +
  geom_text(
    data = subset(sig_table, variable == "C"),
    aes(x = 1.5, y = Inf, label = stars),
    inherit.aes = FALSE,
    vjust = 1.2,
    size = 6) + 
  theme_bw() + 
  theme +
  theme(
    plot.tag = element_text(face = "bold", size = 18),
    plot.tag.position = c(0.03, 0.98))  

#mol_N
RGM_N_mean<- data.frame(soilAge=c('rgm','rgm'), Type=c('control', 'latrine'), mol_N=c(21.37143, 1976.61429))
LIA_N_mean<-data.frame(soilAge=c('lia','lia'), Type=c('control', 'latrine'), mol_N=c(415.52, 1970.44))

both_N <- nutrient[c(1:4,6:8,11:27),] %>% 
  ggplot(., aes(x=Type, y=mol_N, color=Type, group=Type))+
    geom_jitter(width=0.07, height=0, size=3, alpha=.4)+
    geom_point(data=RGM_N_mean, aes(x = Type, y = mol_N, color=Type), size=7, alpha=1) +
    geom_point(data=LIA_N_mean, aes(x = Type, y = mol_N, color=Type), size=7, alpha=1) +
    stat_summary(aes(x=Type, y=mol_N), geom="errorbar", fun.data="mean_se",
                 fun.args=list(mult=1), size=1, width=.4) +
  scale_color_manual(values=c('cyan3','#9C6EB0'))+ 
    theme_bw()+
  scale_x_discrete(labels = c(
    "control" = "Reference",
    "latrine" = "Latrine")) +
  labs(
    x = NULL,
    y = "Nitrogen (µmol/g)", 
    tag = "(b)") +
  facet_wrap(~soilAge, labeller = labeller(soilAge = c(
    "rgm" = "RGM", "lia" = "LIA")))+
  geom_text(
    data = subset(sig_table, variable == "N"),
    aes(x = 1.5, y = Inf, label = stars),
    inherit.aes = FALSE,
    vjust = 1.2,
    size = 6) + theme_bw() + 
  theme +
  theme(
    plot.tag = element_text(face = "bold", size = 18),
    plot.tag.position = c(0.03, 0.98)) 

#CN ratio
RGM_CN_mean<- data.frame(soilAge=c('rgm','rgm'), Type=c('control', 'latrine'), CN_Ratio=c(mean(wide_RGM$CN_Ratio_control), mean(wide_RGM$CN_Ratio_latrine)))
LIA_CN_mean<-data.frame(soilAge=c('lia','lia'), Type=c('control', 'latrine'), CN_Ratio=c(mean(wide_LIA$CN_Ratio_control), mean(wide_LIA$CN_Ratio_latrine)))

both_cn <- ggplot(nutrient_plot, aes(x=Type, y=CN_Ratio, color=Type, group=Type))+
  geom_jitter(width=0.07, height=0, size=3, alpha=.4)+
  geom_point(data=RGM_CN_mean, aes(x = Type, y = CN_Ratio, color=Type), size=7, alpha=1) +
  geom_point(data=LIA_CN_mean, aes(x = Type, y = CN_Ratio, color=Type), size=7, alpha=1) +
  stat_summary(aes(x=Type, y=CN_Ratio), geom="errorbar", fun.data="mean_se",
               fun.args=list(mult=1), size=1, width=.4) +
  scale_color_manual(values=c('cyan3','#9C6EB0'))+ 
  theme_bw()+
  scale_x_discrete(labels = c(
    "control" = "Reference",
    "latrine" = "Latrine")) +
  labs(
    x = NULL,
    y = "C:N ratio", 
    tag = "(e)") +
  facet_wrap(~soilAge, labeller = labeller(soilAge = c(
    "rgm" = "RGM", "lia" = "LIA")))+
  geom_text(
    data = subset(sig_table, variable == "CN"),
    aes(x = 1.5, y = Inf, label = stars),
    inherit.aes = FALSE,
    vjust = 1.2,
    size = 6) + theme_bw() + 
  theme +
  theme(
    plot.tag = element_text(face = "bold", size = 18),
    plot.tag.position = c(0.03, 0.98)) 

#d15N ratio
RGM_d15N_mean<- data.frame(soilAge=c('rgm','rgm'), Type=c('control', 'latrine'), d15N=c(mean(wide_RGM$d15N_control), mean(wide_RGM$d15N_latrine)))
LIA_d15N_mean<-data.frame(soilAge=c('lia','lia'), Type=c('control', 'latrine'), d15N=c(mean(wide_LIA$d15N_control), mean(wide_LIA$d15N_latrine)))

both_d15N <- ggplot(nutrient, aes(x=Type, y=d15N, color=Type, group=Type))+
  geom_jitter(width=0.07, height=0, size=3, alpha=.4)+
  geom_point(data=RGM_d15N_mean, aes(x = Type, y = d15N, color=Type), size=7, alpha=1) +
  geom_point(data=LIA_d15N_mean, aes(x = Type, y = d15N, color=Type), size=7, alpha=1) +
  stat_summary(aes(x=Type, y=d15N), geom="errorbar", fun.data="mean_se",
               fun.args=list(mult=1), size=1, width=.4) +
  scale_color_manual(values=c('cyan3','#9C6EB0'))+ 
  theme_bw()+
  scale_x_discrete(labels = c(
    "control" = "Reference",
    "latrine" = "Latrine")) +
  labs(
    x = NULL,
    y = "𝝳15N", 
    tag = "(d)") +
  facet_wrap(~soilAge, labeller = labeller(soilAge = c(
    "rgm" = "RGM", "lia" = "LIA")))+
  geom_text(
    data = subset(sig_table, variable == "d15N"),
    aes(x = 1.5, y = Inf, label = stars),
    inherit.aes = FALSE,
    vjust = 1.2,
    size = 6) + theme_bw() + 
  theme +
  theme(
    plot.tag = element_text(face = "bold", size = 18),
    plot.tag.position = c(0.03, 0.98)) 

#d13C ratio
RGM_d13C_mean<- data.frame(soilAge=c('rgm','rgm'), Type=c('control', 'latrine'), d13C=c(mean(wide_RGM$d13C_control), mean(wide_RGM$d13C_latrine)))
LIA_d13C_mean<-data.frame(soilAge=c('lia','lia'), Type=c('control', 'latrine'), d13C=c(mean(wide_LIA$d13C_control), mean(wide_LIA$d13C_latrine)))

both_d13C <- ggplot(nutrient, aes(x=Type, y=d13C, color=Type, group=Type))+
  geom_jitter(width=0.07, height=0, size=3, alpha=.4)+
  geom_point(data=RGM_d13C_mean, aes(x = Type, y = d13C, color=Type), size=7, alpha=1) +
  geom_point(data=LIA_d13C_mean, aes(x = Type, y = d13C, color=Type), size=7, alpha=1) +
  stat_summary(aes(x=Type, y=d13C), geom="errorbar", fun.data="mean_se",
               fun.args=list(mult=1), size=1, width=.4) +
  scale_color_manual(values=c('cyan3','#9C6EB0'))+ 
  theme_bw()+
  scale_x_discrete(labels = c(
    "control" = "Reference",
    "latrine" = "Latrine")) +
  labs(
    x = NULL,
    y = "𝝳13C", 
    tag = "(c)") +
  facet_wrap(~soilAge, labeller = labeller(soilAge = c(
  "rgm" = "RGM", "lia" = "LIA")))+
  geom_text(
    data = subset(sig_table, variable == "d13C"),
    aes(x = 1.5, y = Inf, label = stars),
    inherit.aes = FALSE,
    vjust = 1.2,
    size = 6) + theme_bw() + 
  theme +
  theme(
    plot.tag = element_text(face = "bold", size = 18),
    plot.tag.position = c(0.03, 0.98)) 

#plot all together 
nutrient_plots <- wrap_plots(both_c, both_N, both_d13C, both_d15N, both_cn, ncol = 5)
nutrient_plots

both_c + both_N + both_d13C + both_d15N + both_cn

# nutrients only for manuscript: 

c_and_n <- both_c + both_N 
others <- both_d13C + both_d15N + both_cn
nutrient_plots <- c_and_n / others
nutrient_plots
# export 1600 x 1000

#just c and n for graphical abstract - 1500 x 900
both_c / both_N





# summary table for reporting in discussion -------------------------------
nutrient_summary <- function(data) {
  data %>%
    group_by(Type) %>%
    summarise(
      n = n(),
      mean_N = mean(mol_N, na.rm = TRUE),
      SE_N = sd(mol_N, na.rm = TRUE) / sqrt(sum(!is.na(mol_N))),
      mean_C = mean(mol_C, na.rm = TRUE),
      SE_C = sd(mol_C, na.rm = TRUE) / sqrt(sum(!is.na(mol_C))),
      mean_CN = mean(CN_Ratio, na.rm = TRUE),
      SE_CN = sd(CN_Ratio, na.rm = TRUE) / sqrt(sum(!is.na(CN_Ratio))),
      mean_d15N = mean(d15N, na.rm = TRUE),
      SE_d15N = sd(d15N, na.rm = TRUE) / sqrt(sum(!is.na(d15N))),
      mean_d13C = mean(d13C, na.rm = TRUE),
      SE_d13C = sd(d13C, na.rm = TRUE) / sqrt(sum(!is.na(d13C))),
      .groups = "drop"
    )
}

LIA_summary <- nutrient_summary(nut_LIA)
RGM_summary <- nutrient_summary(nut_RGM)
LIA_summary
RGM_summary


# plotting isotopes together sensu schmidt (2022) fig 4 ----------------------------------------------

both_isos <- ggplot(nutrient_plot, aes(x=d13C, y=d15N, color=Type))+
  geom_point(size=7, alpha=1) +
  scale_color_manual(values=c('cyan3','#9C6EB0'),
                     labels=c("Reference", "Latrine"))+ 
  theme_bw()+
  scale_x_continuous() +
  labs(
    x = "δ 13C",
    y = "δ 15N") +
  facet_wrap(~soilAge, labeller = labeller(soilAge = c(
    "rgm" = "RGM", "lia" = "LIA")))+
  theme + 
  theme(
    plot.tag = element_text(face = "bold", size = 18),
    plot.tag.position = c(0.03, 0.98), 
    legend.position = "right", 
    legend.title = element_blank(), 
    legend.text = element_text(size = 14))

both_isos <- ggplot(nutrient_plot, aes(x=d13C, y=d15N, color=Type, shape=soilAge))+
  geom_point(size=7, alpha=1) +
  scale_color_manual(values=c('cyan3','#9C6EB0'),
                     labels=c("Reference", "Latrine"))+ 
  scale_shape_manual(values=c("rgm" = 16, "lia" = 18),
                     labels=c("rgm" = "RGM", "lia" = "LIA"))+
  theme_bw()+
  scale_x_continuous() +
  labs(
    x = expression(bold(δ^{13}*C~("\u2030"))),
    y = expression(bold(δ^{15}*N~("\u2030"))), 
    color = "Substrate type", 
    shape = "Substrate age") +
  theme + 
  theme(
    plot.tag = element_text(face = "bold", size = 18),
    plot.tag.position = c(0.03, 0.98), 
    legend.position = "right", 
    legend.title = element_text(face = "bold", size = 16),
    legend.text = element_text(size = 14))
both_isos
#1000 x 800


# pairwise isotope plots --------------------------------------------------
#set jitter parameters
jitter_pos <- position_jitter(width = 0.1, height = 0, seed = 1)
iso_pairs_d13C <- ggplot(nutrient_plot, aes(x = Type, y = d13C, 
                                  color = Type, group = Type)) +
  # line to connect paired samples
  geom_line(aes(group = Location),
            position = jitter_pos,
            color = "gray60",
            linewidth = 0.75,
            alpha = 0.75) +
  
  #  sample points
  geom_point(position = jitter_pos, size = 3, alpha = .4) +
  
  geom_point(data = RGM_d13C_mean, 
             aes(x = Type, y = d13C, color = Type), 
             size = 7, alpha = 1) +
  
  geom_point(data = LIA_d13C_mean, 
             aes(x = Type, y = d13C, color = Type), 
             size = 7, alpha = 1) +
  
  stat_summary(aes(x = Type, y = d13C), 
               geom = "errorbar", fun.data = "mean_se",
               fun.args = list(mult = 1), size = 1, width = .4) +
  
  scale_color_manual(values = c('cyan3', '#9C6EB0')) +
  theme_bw() +
  scale_x_discrete(labels = c(
    "control" = "Reference",
    "latrine" = "Latrine")) +
  labs(
    x = NULL,
    y = expression(bold(δ^{13}*C~("\u2030"))),
    tag = "(c)") +
  facet_wrap(~soilAge, labeller = labeller(soilAge = c(
    "rgm" = "RGM", "lia" = "LIA"))) +
  geom_text(
    data = subset(sig_table, variable == "d13C"),
    aes(x = 1.5, y = Inf, label = stars),
    inherit.aes = FALSE,
    vjust = 1.2,
    size = 6) +
  theme_bw() +
  theme +
  theme(
    plot.tag = element_text(face = "bold", size = 18),
    plot.tag.position = c(0.03, 0.98))





iso_pairs_d15N <- ggplot(nutrient_plot, aes(x = Type, y = d15N, 
                                       color = Type, group = Type)) +
  # line to connect paired samples
  geom_line(aes(group = Location),
            position = jitter_pos,
            color = "gray60",
            linewidth = 0.75,
            alpha = 0.75) +
  
  #  sample points
  geom_point(position = jitter_pos, size = 3, alpha = .4) +
  
  geom_point(data = RGM_d15N_mean, 
             aes(x = Type, y = d15N, color = Type), 
             size = 7, alpha = 1) +
  
  geom_point(data = LIA_d15N_mean, 
             aes(x = Type, y = d15N, color = Type), 
             size = 7, alpha = 1) +
  
  stat_summary(aes(x = Type, y = d15N), 
               geom = "errorbar", fun.data = "mean_se",
               fun.args = list(mult = 1), size = 1, width = .4) +
  
  scale_color_manual(values = c('cyan3', '#9C6EB0')) +
  theme_bw() +
  scale_x_discrete(labels = c(
    "control" = "Reference",
    "latrine" = "Latrine")) +
  labs(
    x = NULL,
    y = expression(bold(δ^{15}*N~("\u2030"))),
    tag = "(d)") +
  facet_wrap(~soilAge, labeller = labeller(soilAge = c(
    "rgm" = "RGM", "lia" = "LIA"))) +
  geom_text(
    data = subset(sig_table, variable == "d15N"),
    aes(x = 1.5, y = Inf, label = stars),
    inherit.aes = FALSE,
    vjust = 1.2,
    size = 6) +
  theme_bw() +
  theme +
  theme(
    plot.tag = element_text(face = "bold", size = 18),
    plot.tag.position = c(0.03, 0.98))


c_and_n <- both_c + both_N 
others <- iso_pairs_d13C + iso_pairs_d15N + both_cn
nutrient_plots <- c_and_n / others
nutrient_plots

# 1400 x 800




############ latrines----
#filter for just latrines
nut_lat<- nutrient %>% 
  filter(Type=='latrine') %>% 
  filter(!is.na(mol_C))

#make data wide
wide_lat<-pivot_wider(names_from='soilAge', values_from=c('mass_N','mol_N','Mass_C','mol_C','d15N','d13C','CN_Ratio'), data=nut_lat)

#normality test on the difference between columns
shapiro.test(nut_lat$mol_N)
shapiro.test(nut_lat$mol_C)
shapiro.test(nut_lat$d15N)
shapiro.test(nut_lat$d13C) # not normal
shapiro.test(nut_lat$CN_Ratio)

qqnorm(nut_lat$d13C)

#run paired ttest for control and latrine
t.test(mol_N~soilAge, data=nut_lat)
t.test(mol_C~soilAge, data=nut_lat)
t.test(d15N~soilAge, data=nut_lat)
t.test(CN_Ratio~soilAge, data=nut_lat)
#none of these are different

wilcox.test(d13C~soilAge, data=nut_lat) # not different


############ controls----
#filter for just controls
nut_con<- nutrient %>% 
  filter(Type=='control') %>% 
  filter(!is.na(mol_C))

#make data wide
wide_con<-pivot_wider(names_from='soilAge', values_from=c('mass_N','mol_N','Mass_C','mol_C','d15N','d13C','CN_Ratio'), data=nut_con)

#normality test on the difference between columns
shapiro.test(con_lat$mol_N) #not norm
shapiro.test(con_lat$mol_C) #not norm
shapiro.test(con_lat$d15N)
shapiro.test(con_lat$d13C) 
shapiro.test(con_lat$CN_Ratio)

qqnorm(nut_lat$d13C)

#run paired ttest for normal nutrients 
t.test(d13C~soilAge, data=nut_con) #no diff 
t.test(d15N~soilAge, data=nut_lat) #no diff 
t.test(CN_Ratio~soilAge, data=nut_lat) #marginal? 

#wilcoxon for non-normal nutrients 
wilcox.test(mol_N~soilAge, data=nut_lat) 
wilcox.test(mol_C~soilAge, data=nut_lat)
#no difference 




# for sicb ----------------------------------------------------------------


ggplot(nutrient_plot, aes(x=Type, y=mol_C, color=Type, group=Type))+
  geom_jitter(width=0.07, height=0, size=3, alpha=.4)+
  geom_point(data=RGM_C_mean, aes(x = Type, y = mol_C, color=Type), size=7, alpha=1) +
  geom_point(data=LIA_C_mean, aes(x = Type, y = mol_C, color=Type), size=7, alpha=1) +
  stat_summary(aes(x=Type, y=mol_C), geom="errorbar", fun.data="mean_se",
               fun.args=list(mult=1), size=1, width=.4) +
  scale_color_manual(values=c('cyan3','#9C6EB0'))+ 
  theme_bw()+
  scale_x_discrete(labels = c(
    "control" = "Reference",
    "latrine" = "Latrine")) +
 ggtitle("Carbon (µmol/g)") +
  facet_wrap(~soilAge, labeller = labeller(soilAge = c(
    "rgm" = "RGM", "lia" = "LIA"))) +
  geom_text(
    data = subset(sig_table, variable == "C"),
    aes(x = 1.5, y = Inf, label = stars),
    inherit.aes = FALSE,
    vjust = 1.2,
    size = 6) + 
  labs( y = NULL, 
        x = NULL) +
  theme_bw() + 
  theme +
  theme(
    plot.tag = element_text(face = "bold", size = 18),
    plot.tag.position = c(0.03, 0.98)) + 
  theme(plot.title = element_text(size = 16, hjust = 0.5, face = "bold"))


nutrient[c(1:4,6:8,11:27),] %>% 
  ggplot(., aes(x=Type, y=mol_N, color=Type, group=Type))+
  geom_jitter(width=0.07, height=0, size=3, alpha=.4)+
  geom_point(data=RGM_N_mean, aes(x = Type, y = mol_N, color=Type), size=7, alpha=1) +
  geom_point(data=LIA_N_mean, aes(x = Type, y = mol_N, color=Type), size=7, alpha=1) +
  stat_summary(aes(x=Type, y=mol_N), geom="errorbar", fun.data="mean_se",
               fun.args=list(mult=1), size=1, width=.4) +
  scale_color_manual(values=c('cyan3','#9C6EB0'))+ 
  theme_bw()+
  scale_x_discrete(labels = c(
    "control" = "Reference",
    "latrine" = "Latrine")) +
  ggtitle("Nitrogen (µmol/g)") + 
  labs( y = NULL, 
        x = NULL) +
  facet_wrap(~soilAge, labeller = labeller(soilAge = c(
    "rgm" = "RGM", "lia" = "LIA")))+
  geom_text(
    data = subset(sig_table, variable == "N"),
    aes(x = 1.5, y = Inf, label = stars),
    inherit.aes = FALSE,
    vjust = 1.2,
    size = 6) + theme_bw() + 
  theme +
  theme(
    plot.tag = element_text(face = "bold", size = 18),
    plot.tag.position = c(0.03, 0.98)) + 
  theme(plot.title = element_text(size = 16, hjust = 0.5, face = "bold"))

