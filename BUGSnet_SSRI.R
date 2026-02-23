library(BUGSnet)
#> Loading required package: rjags
#> Loading required package: coda
#> Linked to JAGS 4.3.0
#> Loaded modules: basemod,bugs
#> 
#>  This version of BUGSnet is distributed under the Creative Commons
#> Attribution-NonCommercial-ShareAlike 4.0 International (CC BY-NC-SA 4.0).
#> You are responsible for conforming to the terms of this license.
#> Commercial use is strictly prohibited. Contact the authors for more information.
setwd("D:/2024/十四五/CSU数据初筛")
df<-read.csv("outcomes1.csv")
df$study<-paste0(df$name," ",df$year)

# For SSRI.90
df_SSRI_90<-df[!is.na(df$SSRI.90.),]
dich.slr <- data.prep(arm.data = df_SSRI_90,
                      varname.t = "group",
                      varname.s = "study")
pdf("BUGnet_SSRI90.pdf", width = 9, height = 6)
net.plot(dich.slr, node.scale = 1.5, edge.scale=1,layout = "layout_in_circle", 
         node.colour = "orange",  edge.colour = "black",
         edge.lab.colour = "steelblue")
dev.off()
#Generate Network Characteristics via net.tab()
network.char <- net.tab(data = dich.slr,
                        outcome = "SSRI.90.",
                        N = "n", 
                        type.outcome = "binomial",
                        time = NULL)
network.char$network
network.char$intervention
network.char$comparison
write.csv(network.char$network, "network_char_SSRI90.csv", row.names = FALSE)
write.csv(network.char$intervention, "intervention_SSRI90.csv", row.names = FALSE)
write.csv(network.char$comparison, "comparison_SSRI90.csv", row.names = FALSE)

pdf("distri_SSRI90.pdf", width = 23, height = 12)
data.plot(
  dich.slr,
  covariate = "n",
  half.length = NULL,
  by = "study",
  avg.hline = TRUE,
  fill.str = NULL,
  text.size = 20,
  coord.flip = FALSE
)
dev.off()
#Since our outcome is dichotomous, and we are not interested in event rates, we are using the “binomial” family. In our case, we want to compare relative risks, so we are using the log link. If you are interested in using an odds ratio, set link="logit".
#其中“logit”用于二分类数据的比值比（Odds Ratio），“log”用于二分类数据的风险比（Risk Ratio）或计数数据的比率（RateRatio）；“cloglog”用于二分类数据的危险比（Hazard Ratio）；identity用于连续性数据
fixed_effects_model <- nma.model(data=dich.slr,
                                 outcome="SSRI.90.",
                                 N="n",
                                 reference="Loratadine",
                                 family="binomial",
                                 link="log",
                                 effects="fixed")

random_effects_model <- nma.model(data=dich.slr,
                                  outcome="SSRI.90.",
                                  N="n",
                                  reference="Loratadine",
                                  family="binomial",
                                  link="log",
                                  effects="random")

set.seed(20190829)
fixed_effects_results <- nma.run(fixed_effects_model,
                                 n.adapt=1000,
                                 n.burnin=1000,
                                 n.iter=10000)

random_effects_results <- nma.run(random_effects_model,
                                  n.adapt=1000,
                                  n.burnin=1000,
                                  n.iter=10000)
summary(fixed_effects_results)

nma.diag(fixed_effects_results)
#Assess model fit
pdf("F v.s. R_SSRI90.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
nma.fit(fixed_effects_results, main = "Fixed Effects Model" )
nma.fit(random_effects_results, main= "Random Effects Model")
dev.off()
#Results
#Sucra Plot
library(ggplot2)
#SUCRA越高越好
sucra.out <- nma.rank(fixed_effects_results, largerbetter=T, sucra.palette= "Set1")
sucra.out$sucraplot
ggsave("sucra_SSRI90.pdf", width = 7.5, height = 4)
#绘制排序概率图（rankogram）# 颜色越淡越好
sucra.out$rankogram +theme(axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1))


#League Heat Plot
league.out <- nma.league(fixed_effects_results,  
                         central.tdcy="median",
                         order = sucra.out$order,
                         log.scale =FALSE,low.colour = "springgreen4", mid.colour = "white",high.colour = "red", digits = 2)
league.out$heatplot + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave("league_SSRI90.pdf", width = 13, height = 9)

#Forest Plot
sample_sizes <- aggregate(n ~ group, data = df_SSRI_90, sum)

forest_plot<-nma.forest(fixed_effects_results,
           central.tdcy="median",
           log.scale =TRUE,
           order = rev(sucra.out$order),
           comparator = "Loratadine")

forest_data <- forest_plot$data

# 合并样本量信息
forest_data <- forest_data %>%
  left_join(sample_sizes, by = c("trt" = "group"))

# 重新绘制森林图并添加样本量
forest_plot +
  geom_text(
    data = forest_data,
    aes(x = trt, y = -2, label = paste("(", n,")")),
    hjust = -0.1, vjust = 0.5, size = 3, color = "blue"
  )
ggsave("forest_SSRI90.pdf", width = 5, height = 5)

#Check inconsistency
fe_inconsistency_model <- nma.model(data=dich.slr,
                                    outcome="SSRI.90.",
                                    N="n",
                                    reference="Loratadine",
                                    family="binomial",
                                    type = "inconsistency",
                                    link="log",
                                    effects="fixed")

fe_inconsistency_results <- nma.run(fe_inconsistency_model,
                                    n.adapt=1000,
                                    n.burnin=1000,
                                    n.iter=10000)
pdf("C v.s. inC_SSRI.90.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
fe_model_fit <- nma.fit(fixed_effects_results,main = "Consistency Model")
inconsist_model_fit <- nma.fit(fe_inconsistency_results,main = "Inconsistency Model")
dev.off()
nma.compare(fe_model_fit, inconsist_model_fit, main = "Consistency Model vs. Inconsistency Model")

### SSRI 70
library(BUGSnet)
#> Loading required package: rjags
#> Loading required package: coda
#> Linked to JAGS 4.3.0
#> Loaded modules: basemod,bugs
#> 
#>  This version of BUGSnet is distributed under the Creative Commons
#> Attribution-NonCommercial-ShareAlike 4.0 International (CC BY-NC-SA 4.0).
#> You are responsible for conforming to the terms of this license.
#> Commercial use is strictly prohibited. Contact the authors for more information.
setwd("D:/2024/十四五/CSU数据初筛")
df<-read.csv("CHM_addon_meta3.csv")
df$study<-paste0(df$name," ",df$year)

# For SSRI.70
df_SSRI_70<-df[!is.na(df$SSRI.70.),]
dich.slr <- data.prep(arm.data = df_SSRI_70,
                      varname.t = "group",
                      varname.s = "study")


pdf("BUGnet_SSRI70.pdf", width = 9, height = 6)
net.plot(dich.slr, node.scale = 1.5, edge.scale=1,layout = "layout_in_circle", 
         node.colour = "orange",  edge.colour = "black",
         edge.lab.colour = "steelblue")
dev.off()
#Generate Network Characteristics via net.tab()
network.char <- net.tab(data = dich.slr,
                        outcome = "SSRI.70.",
                        N = "n", 
                        type.outcome = "binomial",
                        time = NULL)
network.char$network
network.char$intervention
network.char$comparison
write.csv(network.char$network, "network_char_SSRI70.csv", row.names = FALSE)
write.csv(network.char$intervention, "intervention_SSRI70.csv", row.names = FALSE)
write.csv(network.char$comparison, "comparison_SSRI70.csv", row.names = FALSE)

pdf("distri_SSRI70.pdf", width = 6, height = 10)
data.plot(
  dich.slr,
  covariate = "n",
  half.length = NULL,
  by = "study",
  avg.hline = TRUE,
  fill.str = NULL,
  text.size = 20,
  coord.flip = FALSE
)
dev.off()
#Since our outcome is dichotomous, and we are not interested in event rates, we are using the “binomial” family. In our case, we want to compare relative risks, so we are using the log link. If you are interested in using an odds ratio, set link="logit".
#其中“logit”用于二分类数据的比值比（Odds Ratio），“log”用于二分类数据的风险比（Risk Ratio）或计数数据的比率（RateRatio）；“cloglog”用于二分类数据的危险比（Hazard Ratio）；identity用于连续性数据
fixed_effects_model <- nma.model(data=dich.slr,
                                 outcome="SSRI.70.",
                                 N="n",
                                 reference="Loratadine",
                                 family="binomial",
                                 link="log",
                                 effects="fixed")

random_effects_model <- nma.model(data=dich.slr,
                                  outcome="SSRI.70.",
                                  N="n",
                                  reference="Loratadine",
                                  family="binomial",
                                  link="log",
                                  effects="random")

set.seed(20190829)
fixed_effects_results <- nma.run(fixed_effects_model,
                                 n.adapt=1000,
                                 n.burnin=1000,
                                 n.iter=10000)

random_effects_results <- nma.run(random_effects_model,
                                  n.adapt=1000,
                                  n.burnin=1000,
                                  n.iter=10000)
summary(fixed_effects_results)

nma.diag(fixed_effects_results)
#Assess model fit
pdf("F v.s. R_SSRI70.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
nma.fit(fixed_effects_results, main = "Fixed Effects Model" )
nma.fit(random_effects_results, main= "Random Effects Model")
dev.off()
#Results
#Sucra Plot
library(ggplot2)
#SUCRA越高越好
sucra.out <- nma.rank(random_effects_results, largerbetter=T, sucra.palette= "Set1")
sucra.out$sucraplot
ggsave("sucra_SSRI70.pdf", width = 7.5, height = 4)
#绘制排序概率图（rankogram）# 颜色越淡越好
sucra.out$rankogram +theme(axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1))


#League Heat Plot
league.out <- nma.league(random_effects_results,  
                         central.tdcy="median",
                         order = sucra.out$order,
                         log.scale =FALSE,low.colour = "springgreen4", mid.colour = "white",high.colour = "red", digits = 2)
league.out$heatplot + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave("league_SSRI70.pdf", width = 6, height = 4)

#Forest Plot
sample_sizes <- aggregate(n ~ group, data = df, sum)

forest_plot<-nma.forest(random_effects_results,
                        central.tdcy="median",
                        log.scale =TRUE,
                        order = rev(sucra.out$order),
                        comparator = "Loratadine")

forest_data <- forest_plot$data

# 合并样本量信息
forest_data <- forest_data %>%
  left_join(sample_sizes, by = c("trt" = "group"))

# 重新绘制森林图并添加样本量
forest_plot +
  geom_text(
    data = forest_data,
    aes(x = trt, y = -2, label = paste("(", n,")")),
    hjust = -0.1, vjust = 0.5, size = 3, color = "blue"
  )
ggsave("forest_SSRI70.pdf", width = 5, height = 4)

#Check inconsistency
fe_inconsistency_model <- nma.model(data=dich.slr,
                                    outcome="SSRI.70.",
                                    N="n",
                                    reference="Loratadine",
                                    family="binomial",
                                    type = "inconsistency",
                                    link="log",
                                    effects="random")

fe_inconsistency_results <- nma.run(fe_inconsistency_model,
                                    n.adapt=1000,
                                    n.burnin=1000,
                                    n.iter=10000)
pdf("C v.s. inC_SSRI.70.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
fe_model_fit <- nma.fit(fixed_effects_results,main = "Consistency Model")
inconsist_model_fit <- nma.fit(fe_inconsistency_results,main = "Inconsistency Model")
dev.off()
nma.compare(fe_model_fit, inconsist_model_fit, main = "Consistency Model vs. Inconsistency Model")


## SSRI 60
library(BUGSnet)
#> Loading required package: rjags
#> Loading required package: coda
#> Linked to JAGS 4.3.0
#> Loaded modules: basemod,bugs
#> 
#>  This version of BUGSnet is distributed under the Creative Commons
#> Attribution-NonCommercial-ShareAlike 4.0 International (CC BY-NC-SA 4.0).
#> You are responsible for conforming to the terms of this license.
#> Commercial use is strictly prohibited. Contact the authors for more information.
setwd("D:/2024/十四五/CSU数据初筛")
df<-read.csv("CHM_addon_meta3.csv")
df$study<-paste0(df$name," ",df$year)

# For SSRI.60
df_SSRI_60<-df[!is.na(df$SSRI.60.),]
dich.slr <- data.prep(arm.data = df_SSRI_60,
                      varname.t = "group",
                      varname.s = "study")


pdf("BUGnet_SSRI60.pdf", width = 9, height = 6)
net.plot(dich.slr, node.scale = 1.5, edge.scale=1,layout = "layout_in_circle", 
         node.colour = "orange",  edge.colour = "black",
         edge.lab.colour = "steelblue")
dev.off()
#Generate Network Characteristics via net.tab()
network.char <- net.tab(data = dich.slr,
                        outcome = "SSRI.60.",
                        N = "n", 
                        type.outcome = "binomial",
                        time = NULL)
network.char$network
network.char$intervention
network.char$comparison
write.csv(network.char$network, "network_char_SSRI60.csv", row.names = FALSE)
write.csv(network.char$intervention, "intervention_SSRI60.csv", row.names = FALSE)
write.csv(network.char$comparison, "comparison_SSRI60.csv", row.names = FALSE)

pdf("distri_SSRI60.pdf", width = 16, height = 10)
data.plot(
  dich.slr,
  covariate = "n",
  half.length = NULL,
  by = "study",
  avg.hline = TRUE,
  fill.str = NULL,
  text.size = 20,
  coord.flip = FALSE
)
dev.off()
#Since our outcome is dichotomous, and we are not interested in event rates, we are using the “binomial” family. In our case, we want to compare relative risks, so we are using the log link. If you are interested in using an odds ratio, set link="logit".
#其中“logit”用于二分类数据的比值比（Odds Ratio），“log”用于二分类数据的风险比（Risk Ratio）或计数数据的比率（RateRatio）；“cloglog”用于二分类数据的危险比（Hazard Ratio）；identity用于连续性数据
fixed_effects_model <- nma.model(data=dich.slr,
                                 outcome="SSRI.60.",
                                 N="n",
                                 reference="Loratadine",
                                 family="binomial",
                                 link="log",
                                 effects="fixed")

random_effects_model <- nma.model(data=dich.slr,
                                  outcome="SSRI.60.",
                                  N="n",
                                  reference="Loratadine",
                                  family="binomial",
                                  link="log",
                                  effects="random")

set.seed(20190829)
fixed_effects_results <- nma.run(fixed_effects_model,
                                 n.adapt=1000,
                                 n.burnin=1000,
                                 n.iter=10000)

random_effects_results <- nma.run(random_effects_model,
                                  n.adapt=1000,
                                  n.burnin=1000,
                                  n.iter=10000)
summary(fixed_effects_results)

nma.diag(fixed_effects_results)
#Assess model fit
pdf("F v.s. R_SSRI60.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
nma.fit(fixed_effects_results, main = "Fixed Effects Model" )
nma.fit(random_effects_results, main= "Random Effects Model")
dev.off()
#Results
#Sucra Plot
library(ggplot2)
#SUCRA越高越好
sucra.out <- nma.rank(random_effects_results, largerbetter=T, sucra.palette= "Set1")
sucra.out$sucraplot
ggsave("sucra_SSRI60.pdf", width = 7.5, height = 4)
#绘制排序概率图（rankogram）# 颜色越淡越好
sucra.out$rankogram +theme(axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1))


#League Heat Plot
league.out <- nma.league(random_effects_results,  
                         central.tdcy="median",
                         order = sucra.out$order,
                         log.scale =FALSE,low.colour = "springgreen4", mid.colour = "white",high.colour = "red", digits = 2)
league.out$heatplot + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave("league_SSRI60.pdf", width = 13, height = 8)

#Forest Plot
sample_sizes <- aggregate(n ~ group, data = df_SSRI_60, sum)

forest_plot<-nma.forest(random_effects_results,
                        central.tdcy="median",
                        log.scale =TRUE,
                        order = rev(sucra.out$order),
                        comparator = "Loratadine")

forest_data <- forest_plot$data

# 合并样本量信息
forest_data <- forest_data %>%
  left_join(sample_sizes, by = c("trt" = "group"))

# 重新绘制森林图并添加样本量
forest_plot +
  geom_text(
    data = forest_data,
    aes(x = trt, y = -2, label = paste("(", n,")")),
    hjust = -0.1, vjust = 0.5, size = 3, color = "blue"
  )
ggsave("forest_SSRI60.pdf", width = 5, height = 4)

#Check inconsistency
fe_inconsistency_model <- nma.model(data=dich.slr,
                                    outcome="SSRI.60.",
                                    N="n",
                                    reference="Loratadine",
                                    family="binomial",
                                    type = "inconsistency",
                                    link="log",
                                    effects="random")

fe_inconsistency_results <- nma.run(fe_inconsistency_model,
                                    n.adapt=1000,
                                    n.burnin=1000,
                                    n.iter=10000)
pdf("C v.s. inC_SSRI.60.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
fe_model_fit <- nma.fit(fixed_effects_results,main = "Consistency Model")
inconsist_model_fit <- nma.fit(fe_inconsistency_results,main = "Inconsistency Model")
dev.off()
nma.compare(fe_model_fit, inconsist_model_fit, main = "Consistency Model vs. Inconsistency Model")



######## Short and long SSRI90#########
library(BUGSnet)

median(df$time)
df$study<-paste0(df$name," ",df$year)

# For SSRI.90
df_SSRI_90<-df[!is.na(df$SSRI.90.),]
df_SSRI_90_short<-df_SSRI_90[df_SSRI_90$time<=5,]
dich.slr <- data.prep(arm.data = df_SSRI_90_short,
                      varname.t = "group",
                      varname.s = "study")
pdf("BUGnet_SSRI90_short.pdf", width = 9, height = 6)
net.plot(dich.slr, node.scale = 1.5, edge.scale=1,layout = "layout_in_circle", 
         node.colour = "orange",  edge.colour = "black",
         edge.lab.colour = "steelblue")
dev.off()
#Generate Network Characteristics via net.tab()
network.char <- net.tab(data = dich.slr,
                        outcome = "SSRI.90.",
                        N = "n", 
                        type.outcome = "binomial",
                        time = NULL)
network.char$network
network.char$intervention
network.char$comparison
write.csv(network.char$network, "network_char_SSRI90short.csv", row.names = FALSE)
write.csv(network.char$intervention, "intervention_SSRI90short.csv", row.names = FALSE)
write.csv(network.char$comparison, "comparison_SSRI90short.csv", row.names = FALSE)

pdf("distri_SSRI90short.pdf", width = 23, height = 12)
data.plot(
  dich.slr,
  covariate = "n",
  half.length = NULL,
  by = "study",
  avg.hline = TRUE,
  fill.str = NULL,
  text.size = 20,
  coord.flip = FALSE
)
dev.off()
#Since our outcome is dichotomous, and we are not interested in event rates, we are using the “binomial” family. In our case, we want to compare relative risks, so we are using the log link. If you are interested in using an odds ratio, set link="logit".
#其中“logit”用于二分类数据的比值比（Odds Ratio），“log”用于二分类数据的风险比（Risk Ratio）或计数数据的比率（RateRatio）；“cloglog”用于二分类数据的危险比（Hazard Ratio）；identity用于连续性数据
fixed_effects_model <- nma.model(data=dich.slr,
                                 outcome="SSRI.90.",
                                 N="n",
                                 reference="Loratadine",
                                 family="binomial",
                                 link="log",
                                 effects="fixed")

random_effects_model <- nma.model(data=dich.slr,
                                  outcome="SSRI.90.",
                                  N="n",
                                  reference="Loratadine",
                                  family="binomial",
                                  link="log",
                                  effects="random")

set.seed(20190829)
fixed_effects_results <- nma.run(fixed_effects_model,
                                 n.adapt=1000,
                                 n.burnin=1000,
                                 n.iter=10000)

random_effects_results <- nma.run(random_effects_model,
                                  n.adapt=1000,
                                  n.burnin=1000,
                                  n.iter=10000)
summary(fixed_effects_results)

nma.diag(fixed_effects_results)
#Assess model fit
pdf("F v.s. R_SSRI90short.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
nma.fit(fixed_effects_results, main = "Fixed Effects Model" )
nma.fit(random_effects_results, main= "Random Effects Model")
dev.off()
#Results
#Sucra Plot
library(ggplot2)
#SUCRA越高越好
sucra.out <- nma.rank(fixed_effects_results, largerbetter=T, sucra.palette= "Set1")
sucra.out$sucraplot
ggsave("sucra_SSRI90short.pdf", width = 7.5, height = 4)
#绘制排序概率图（rankogram）# 颜色越淡越好
sucra.out$rankogram +theme(axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1))


#League Heat Plot
league.out <- nma.league(fixed_effects_results,  
                         central.tdcy="median",
                         order = sucra.out$order,
                         log.scale =FALSE,low.colour = "springgreen4", mid.colour = "white",high.colour = "red", digits = 2)
league.out$heatplot + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave("league_SSRI90short.pdf", width = 13, height = 9)

#Forest Plot
sample_sizes <- aggregate(n ~ group, data = df_SSRI_90_short, sum)

forest_plot<-nma.forest(fixed_effects_results,
                        central.tdcy="median",
                        log.scale =TRUE,
                        order = rev(sucra.out$order),
                        comparator = "Loratadine")

forest_data <- forest_plot$data

# 合并样本量信息
forest_data <- forest_data %>%
  left_join(sample_sizes, by = c("trt" = "group"))

# 重新绘制森林图并添加样本量
forest_plot +
  geom_text(
    data = forest_data,
    aes(x = trt, y = -2, label = paste("(", n,")")),
    hjust = -0.1, vjust = 0.5, size = 3, color = "blue"
  )
ggsave("forest_SSRI90short.pdf", width = 5, height = 5)

#Check inconsistency
fe_inconsistency_model <- nma.model(data=dich.slr,
                                    outcome="SSRI.90.",
                                    N="n",
                                    reference="Loratadine",
                                    family="binomial",
                                    type = "inconsistency",
                                    link="log",
                                    effects="fixed")

fe_inconsistency_results <- nma.run(fe_inconsistency_model,
                                    n.adapt=1000,
                                    n.burnin=1000,
                                    n.iter=10000)
pdf("C v.s. inC_SSRI.90short.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
fe_model_fit <- nma.fit(fixed_effects_results,main = "Consistency Model")
inconsist_model_fit <- nma.fit(fe_inconsistency_results,main = "Inconsistency Model")
dev.off()
nma.compare(fe_model_fit, inconsist_model_fit, main = "Consistency Model vs. Inconsistency Model")


df_SSRI_90_long<-df_SSRI_90[df_SSRI_90$time>5,]
dich.slr <- data.prep(arm.data = df_SSRI_90_long,
                      varname.t = "group",
                      varname.s = "study")
pdf("BUGnet_SSRI90_long.pdf", width = 9, height = 6)
net.plot(dich.slr, node.scale = 1.5, edge.scale=1,layout = "layout_in_circle", 
         node.colour = "orange",  edge.colour = "black",
         edge.lab.colour = "steelblue")
dev.off()
#Generate Network Characteristics via net.tab()
network.char <- net.tab(data = dich.slr,
                        outcome = "SSRI.90.",
                        N = "n", 
                        type.outcome = "binomial",
                        time = NULL)
network.char$network
network.char$intervention
network.char$comparison
write.csv(network.char$network, "network_char_SSRI90long.csv", row.names = FALSE)
write.csv(network.char$intervention, "intervention_SSRI90long.csv", row.names = FALSE)
write.csv(network.char$comparison, "comparison_SSRI90long.csv", row.names = FALSE)

pdf("distri_SSRI90long.pdf", width = 7, height = 10)
data.plot(
  dich.slr,
  covariate = "n",
  half.length = NULL,
  by = "study",
  avg.hline = TRUE,
  fill.str = NULL,
  text.size = 20,
  coord.flip = FALSE
)
dev.off()
#Since our outcome is dichotomous, and we are not interested in event rates, we are using the “binomial” family. In our case, we want to compare relative risks, so we are using the log link. If you are interested in using an odds ratio, set link="logit".
#其中“logit”用于二分类数据的比值比（Odds Ratio），“log”用于二分类数据的风险比（Risk Ratio）或计数数据的比率（RateRatio）；“cloglog”用于二分类数据的危险比（Hazard Ratio）；identity用于连续性数据
fixed_effects_model <- nma.model(data=dich.slr,
                                 outcome="SSRI.90.",
                                 N="n",
                                 reference="Loratadine",
                                 family="binomial",
                                 link="log",
                                 effects="fixed")

random_effects_model <- nma.model(data=dich.slr,
                                  outcome="SSRI.90.",
                                  N="n",
                                  reference="Loratadine",
                                  family="binomial",
                                  link="log",
                                  effects="random")

set.seed(20190829)
fixed_effects_results <- nma.run(fixed_effects_model,
                                 n.adapt=1000,
                                 n.burnin=1000,
                                 n.iter=10000)

random_effects_results <- nma.run(random_effects_model,
                                  n.adapt=1000,
                                  n.burnin=1000,
                                  n.iter=10000)
summary(fixed_effects_results)

nma.diag(fixed_effects_results)
#Assess model fit
pdf("F v.s. R_SSRI90long.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
nma.fit(fixed_effects_results, main = "Fixed Effects Model" )
nma.fit(random_effects_results, main= "Random Effects Model")
dev.off()
#Results
#Sucra Plot
library(ggplot2)
#SUCRA越高越好
sucra.out <- nma.rank(fixed_effects_results, largerbetter=T, sucra.palette= "Set1")
sucra.out$sucraplot
ggsave("sucra_SSRI90long.pdf", width = 7.5, height = 4)
#绘制排序概率图（rankogram）# 颜色越淡越好
sucra.out$rankogram +theme(axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1))


#League Heat Plot
league.out <- nma.league(fixed_effects_results,  
                         central.tdcy="median",
                         order = sucra.out$order,
                         log.scale =FALSE,low.colour = "springgreen4", mid.colour = "white",high.colour = "red", digits = 2)
league.out$heatplot + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave("league_SSRI90long.pdf", width = 6, height = 4)

#Forest Plot
sample_sizes <- aggregate(n ~ group, data = df_SSRI_90_long, sum)

forest_plot<-nma.forest(fixed_effects_results,
                        central.tdcy="median",
                        log.scale =TRUE,
                        order = rev(sucra.out$order),
                        comparator = "Loratadine")

forest_data <- forest_plot$data

# 合并样本量信息
forest_data <- forest_data %>%
  left_join(sample_sizes, by = c("trt" = "group"))

# 重新绘制森林图并添加样本量
forest_plot +
  geom_text(
    data = forest_data,
    aes(x = trt, y = -2, label = paste("(", n,")")),
    hjust = -0.1, vjust = 0.5, size = 3, color = "blue"
  )
ggsave("forest_SSRI90long.pdf", width = 5, height = 2.5)

#Check inconsistency
fe_inconsistency_model <- nma.model(data=dich.slr,
                                    outcome="SSRI.90.",
                                    N="n",
                                    reference="Loratadine",
                                    family="binomial",
                                    type = "inconsistency",
                                    link="log",
                                    effects="fixed")

fe_inconsistency_results <- nma.run(fe_inconsistency_model,
                                    n.adapt=1000,
                                    n.burnin=1000,
                                    n.iter=10000)
pdf("C v.s. inC_SSRI.90long.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
fe_model_fit <- nma.fit(fixed_effects_results,main = "Consistency Model")
inconsist_model_fit <- nma.fit(fe_inconsistency_results,main = "Inconsistency Model")
dev.off()
nma.compare(fe_model_fit, inconsist_model_fit, main = "Consistency Model vs. Inconsistency Model")


# For SSRI.60
df_SSRI_60<-df[!is.na(df$SSRI.60.),]
df_SSRI_60_short<-df_SSRI_60[df_SSRI_60$time<=5,]
dich.slr <- data.prep(arm.data = df_SSRI_60_short,
                      varname.t = "group",
                      varname.s = "study")
pdf("BUGnet_SSRI60_short.pdf", width = 9, height = 6)
net.plot(dich.slr, node.scale = 1.5, edge.scale=1,layout = "layout_in_circle", 
         node.colour = "orange",  edge.colour = "black",
         edge.lab.colour = "steelblue")
dev.off()
#Generate Network Characteristics via net.tab()
network.char <- net.tab(data = dich.slr,
                        outcome = "SSRI.60.",
                        N = "n", 
                        type.outcome = "binomial",
                        time = NULL)
network.char$network
network.char$intervention
network.char$comparison
write.csv(network.char$network, "network_char_SSRI60short.csv", row.names = FALSE)
write.csv(network.char$intervention, "intervention_SSRI60short.csv", row.names = FALSE)
write.csv(network.char$comparison, "comparison_SSRI60short.csv", row.names = FALSE)

pdf("distri_SSRI60short.pdf", width = 23, height = 12)
data.plot(
  dich.slr,
  covariate = "n",
  half.length = NULL,
  by = "study",
  avg.hline = TRUE,
  fill.str = NULL,
  text.size = 20,
  coord.flip = FALSE
)
dev.off()
#Since our outcome is dichotomous, and we are not interested in event rates, we are using the “binomial” family. In our case, we want to compare relative risks, so we are using the log link. If you are interested in using an odds ratio, set link="logit".
#其中“logit”用于二分类数据的比值比（Odds Ratio），“log”用于二分类数据的风险比（Risk Ratio）或计数数据的比率（RateRatio）；“cloglog”用于二分类数据的危险比（Hazard Ratio）；identity用于连续性数据
fixed_effects_model <- nma.model(data=dich.slr,
                                 outcome="SSRI.60.",
                                 N="n",
                                 reference="Loratadine",
                                 family="binomial",
                                 link="log",
                                 effects="fixed")

random_effects_model <- nma.model(data=dich.slr,
                                  outcome="SSRI.60.",
                                  N="n",
                                  reference="Loratadine",
                                  family="binomial",
                                  link="log",
                                  effects="random")

set.seed(20160829)
fixed_effects_results <- nma.run(fixed_effects_model,
                                 n.adapt=1000,
                                 n.burnin=1000,
                                 n.iter=10000)

random_effects_results <- nma.run(random_effects_model,
                                  n.adapt=1000,
                                  n.burnin=1000,
                                  n.iter=10000)
summary(fixed_effects_results)

nma.diag(fixed_effects_results)
#Assess model fit
pdf("F v.s. R_SSRI60short.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
nma.fit(fixed_effects_results, main = "Fixed Effects Model" )
nma.fit(random_effects_results, main= "Random Effects Model")
dev.off()
#Results
#Sucra Plot
library(ggplot2)
#SUCRA越高越好
sucra.out <- nma.rank(random_effects_results, largerbetter=T, sucra.palette= "Set1")
sucra.out$sucraplot
ggsave("sucra_SSRI60short.pdf", width = 7.5, height = 4)
#绘制排序概率图（rankogram）# 颜色越淡越好
sucra.out$rankogram +theme(axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1))


#League Heat Plot
league.out <- nma.league(random_effects_results,  
                         central.tdcy="median",
                         order = sucra.out$order,
                         log.scale =FALSE,low.colour = "springgreen4", mid.colour = "white",high.colour = "red", digits = 2)
league.out$heatplot + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave("league_SSRI60short.pdf", width = 13, height = 9)

#Forest Plot
sample_sizes <- aggregate(n ~ group, data = df_SSRI_60_short, sum)

forest_plot<-nma.forest(random_effects_results,
                        central.tdcy="median",
                        log.scale =TRUE,
                        order = rev(sucra.out$order),
                        comparator = "Loratadine")

forest_data <- forest_plot$data

# 合并样本量信息
forest_data <- forest_data %>%
  left_join(sample_sizes, by = c("trt" = "group"))

# 重新绘制森林图并添加样本量
forest_plot +
  geom_text(
    data = forest_data,
    aes(x = trt, y = -2, label = paste("(", n,")")),
    hjust = -0.1, vjust = 0.5, size = 3, color = "blue"
  )
ggsave("forest_SSRI60short.pdf", width = 5, height = 5)

#Check inconsistency
fe_inconsistency_model <- nma.model(data=dich.slr,
                                    outcome="SSRI.60.",
                                    N="n",
                                    reference="Loratadine",
                                    family="binomial",
                                    type = "inconsistency",
                                    link="log",
                                    effects="random")

fe_inconsistency_results <- nma.run(fe_inconsistency_model,
                                    n.adapt=1000,
                                    n.burnin=1000,
                                    n.iter=10000)
pdf("C v.s. inC_SSRI.60short.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
fe_model_fit <- nma.fit(fixed_effects_results,main = "Consistency Model")
inconsist_model_fit <- nma.fit(fe_inconsistency_results,main = "Inconsistency Model")
dev.off()
nma.compare(fe_model_fit, inconsist_model_fit, main = "Consistency Model vs. Inconsistency Model")


df_SSRI_60_long<-df_SSRI_60[df_SSRI_60$time>5,]
dich.slr <- data.prep(arm.data = df_SSRI_60_long,
                      varname.t = "group",
                      varname.s = "study")
pdf("BUGnet_SSRI60_long.pdf", width = 9, height = 6)
net.plot(dich.slr, node.scale = 1.5, edge.scale=1,layout = "layout_in_circle", 
         node.colour = "orange",  edge.colour = "black",
         edge.lab.colour = "steelblue")
dev.off()
#Generate Network Characteristics via net.tab()
network.char <- net.tab(data = dich.slr,
                        outcome = "SSRI.60.",
                        N = "n", 
                        type.outcome = "binomial",
                        time = NULL)
network.char$network
network.char$intervention
network.char$comparison
write.csv(network.char$network, "network_char_SSRI60long.csv", row.names = FALSE)
write.csv(network.char$intervention, "intervention_SSRI60long.csv", row.names = FALSE)
write.csv(network.char$comparison, "comparison_SSRI60long.csv", row.names = FALSE)

pdf("distri_SSRI60long.pdf", width = 7, height = 10)
data.plot(
  dich.slr,
  covariate = "n",
  half.length = NULL,
  by = "study",
  avg.hline = TRUE,
  fill.str = NULL,
  text.size = 20,
  coord.flip = FALSE
)
dev.off()
#Since our outcome is dichotomous, and we are not interested in event rates, we are using the “binomial” family. In our case, we want to compare relative risks, so we are using the log link. If you are interested in using an odds ratio, set link="logit".
#其中“logit”用于二分类数据的比值比（Odds Ratio），“log”用于二分类数据的风险比（Risk Ratio）或计数数据的比率（RateRatio）；“cloglog”用于二分类数据的危险比（Hazard Ratio）；identity用于连续性数据
fixed_effects_model <- nma.model(data=dich.slr,
                                 outcome="SSRI.60.",
                                 N="n",
                                 reference="Loratadine",
                                 family="binomial",
                                 link="log",
                                 effects="fixed")

random_effects_model <- nma.model(data=dich.slr,
                                  outcome="SSRI.60.",
                                  N="n",
                                  reference="Loratadine",
                                  family="binomial",
                                  link="log",
                                  effects="random")

set.seed(20160829)
fixed_effects_results <- nma.run(fixed_effects_model,
                                 n.adapt=1000,
                                 n.burnin=1000,
                                 n.iter=10000)

random_effects_results <- nma.run(random_effects_model,
                                  n.adapt=1000,
                                  n.burnin=1000,
                                  n.iter=10000)
summary(fixed_effects_results)

nma.diag(fixed_effects_results)
#Assess model fit
pdf("F v.s. R_SSRI60long.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
nma.fit(fixed_effects_results, main = "Fixed Effects Model" )
nma.fit(random_effects_results, main= "Random Effects Model")
dev.off()
#Results
#Sucra Plot
library(ggplot2)
#SUCRA越高越好
sucra.out <- nma.rank(fixed_effects_results, largerbetter=T, sucra.palette= "Set1")
sucra.out$sucraplot
ggsave("sucra_SSRI60long.pdf", width = 7.5, height = 4)
#绘制排序概率图（rankogram）# 颜色越淡越好
sucra.out$rankogram +theme(axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1))


#League Heat Plot
league.out <- nma.league(fixed_effects_results,  
                         central.tdcy="median",
                         order = sucra.out$order,
                         log.scale =FALSE,low.colour = "springgreen4", mid.colour = "white",high.colour = "red", digits = 2)
league.out$heatplot + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave("league_SSRI60long.pdf", width = 6, height = 4)

#Forest Plot
sample_sizes <- aggregate(n ~ group, data = df_SSRI_60_long, sum)

forest_plot<-nma.forest(fixed_effects_results,
                        central.tdcy="median",
                        log.scale =TRUE,
                        order = rev(sucra.out$order),
                        comparator = "Loratadine")

forest_data <- forest_plot$data

# 合并样本量信息
forest_data <- forest_data %>%
  left_join(sample_sizes, by = c("trt" = "group"))

# 重新绘制森林图并添加样本量
forest_plot +
  geom_text(
    data = forest_data,
    aes(x = trt, y = -2, label = paste("(", n,")")),
    hjust = -0.1, vjust = 0.5, size = 3, color = "blue"
  )
ggsave("forest_SSRI60long.pdf", width = 5, height = 2.5)

#Check inconsistency
fe_inconsistency_model <- nma.model(data=dich.slr,
                                    outcome="SSRI.60.",
                                    N="n",
                                    reference="Loratadine",
                                    family="binomial",
                                    type = "inconsistency",
                                    link="log",
                                    effects="fixed")

fe_inconsistency_results <- nma.run(fe_inconsistency_model,
                                    n.adapt=1000,
                                    n.burnin=1000,
                                    n.iter=10000)
pdf("C v.s. inC_SSRI.60long.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
fe_model_fit <- nma.fit(fixed_effects_results,main = "Consistency Model")
inconsist_model_fit <- nma.fit(fe_inconsistency_results,main = "Inconsistency Model")
dev.off()
nma.compare(fe_model_fit, inconsist_model_fit, main = "Consistency Model vs. Inconsistency Model")










