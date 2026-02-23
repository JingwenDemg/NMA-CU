library(BUGSnet)
setwd("D:/2024/十四五/CSU数据初筛")
df<-read.csv("outcomes2.csv")
df$study<-paste0(df$name," ",df$year)
df_ROB<-df[df$rob != "Y",]


# ROB quality
# For SSRI.90
df_SSRI_90_ROB<-df_ROB[!is.na(df_ROB$SSRI.90.),]
dich.slr <- data.prep(arm.data = df_SSRI_90_ROB,
                      varname.t = "group",
                      varname.s = "study")
pdf("BUGnet_SSRI90_ROB.pdf", width = 9, height = 6)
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
write.csv(network.char$network, "network_char_SSRI90_ROB.csv", row.names = FALSE)
write.csv(network.char$intervention, "intervention_SSRI90_ROB.csv", row.names = FALSE)
write.csv(network.char$comparison, "comparison_SSRI90_ROB.csv", row.names = FALSE)

pdf("distri_SSRI90_ROB.pdf", width = 23, height = 12)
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

#Assess model fit
pdf("F v.s. R_SSRI90_ROB.pdf", width = 7.5, height = 4)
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
ggsave("sucra_SSRI90_ROB.pdf", width = 7.5, height = 4)
#绘制排序概率图（rankogram）# 颜色越淡越好
sucra.out$rankogram +theme(axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1))


#League Heat Plot
league.out <- nma.league(fixed_effects_results,  
                         central.tdcy="median",
                         order = sucra.out$order,
                         log.scale =FALSE,low.colour = "springgreen4", mid.colour = "white",high.colour = "red", digits = 2)
league.out$heatplot + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave("league_SSRI90_ROB.pdf", width = 13, height = 9)

#Forest Plot
sample_sizes <- aggregate(n ~ group, data = df_SSRI_90_ROB, sum)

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
ggsave("forest_SSRI90_ROB.pdf", width = 5, height = 5)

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
pdf("C v.s. inC_SSRI.90_ROB.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
fe_model_fit <- nma.fit(fixed_effects_results,main = "Consistency Model")
inconsist_model_fit <- nma.fit(fe_inconsistency_results,main = "Inconsistency Model")
dev.off()
nma.compare(fe_model_fit, inconsist_model_fit, main = "Consistency Model vs. Inconsistency Model")


##### For SSRI.60
df_SSRI_60_ROB<-df_ROB[!is.na(df_ROB$SSRI.60.),]
dich.slr <- data.prep(arm.data = df_SSRI_60_ROB,
                      varname.t = "group",
                      varname.s = "study")


pdf("BUGnet_SSRI60_ROB.pdf", width = 9, height = 6)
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
write.csv(network.char$network, "network_char_SSRI60_ROB.csv", row.names = FALSE)
write.csv(network.char$intervention, "intervention_SSRI60_ROB.csv", row.names = FALSE)
write.csv(network.char$comparison, "comparison_SSRI60_ROB.csv", row.names = FALSE)

pdf("distri_SSRI60_ROB.pdf", width = 16, height = 10)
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

#Assess model fit
pdf("F v.s. R_SSRI60_ROB.pdf", width = 7.5, height = 4)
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
ggsave("sucra_SSRI60_ROB.pdf", width = 7.5, height = 4)
#绘制排序概率图（rankogram）# 颜色越淡越好
sucra.out$rankogram +theme(axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1))


#League Heat Plot
league.out <- nma.league(random_effects_results,  
                         central.tdcy="median",
                         order = sucra.out$order,
                         log.scale =FALSE,low.colour = "springgreen4", mid.colour = "white",high.colour = "red", digits = 2)
league.out$heatplot + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave("league_SSRI60_ROB.pdf", width = 13, height = 8)

#Forest Plot
sample_sizes <- aggregate(n ~ group, data = df_SSRI_60_ROB, sum)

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
ggsave("forest_SSRI60_ROB.pdf", width = 5, height = 4)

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
pdf("C v.s. inC_SSRI.60_ROB.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
fe_model_fit <- nma.fit(fixed_effects_results,main = "Consistency Model")
inconsist_model_fit <- nma.fit(fe_inconsistency_results,main = "Inconsistency Model")
dev.off()
nma.compare(fe_model_fit, inconsist_model_fit, main = "Consistency Model vs. Inconsistency Model")



###### For Composition-based ###########

cp<-read.csv("方药组成.csv")
cp$study %in% df$study
df$sensi_cp<-cp$不需要敏感性分析[match(df$study,cp$study)]
df$sensi_cp[is.na(df$sensi_cp)]<- "yes"
df_cp<-df[df$sensi_cp == "yes",]

# For SSRI.90
df_SSRI_90_cp<-df_cp[!is.na(df_cp$SSRI.90.),]
dich.slr <- data.prep(arm.data = df_SSRI_90_cp,
                      varname.t = "group",
                      varname.s = "study")
pdf("BUGnet_SSRI90_cp.pdf", width = 9, height = 6)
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
write.csv(network.char$network, "network_char_SSRI90_cp.csv", row.names = FALSE)
write.csv(network.char$intervention, "intervention_SSRI90_cp.csv", row.names = FALSE)
write.csv(network.char$comparison, "comparison_SSRI90_cp.csv", row.names = FALSE)

pdf("distri_SSRI90_cp.pdf", width = 23, height = 12)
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

#Assess model fit
pdf("F v.s. R_SSRI90_cp.pdf", width = 7.5, height = 4)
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
ggsave("sucra_SSRI90_cp.pdf", width = 7.5, height = 4)
#绘制排序概率图（rankogram）# 颜色越淡越好
sucra.out$rankogram +theme(axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1))


#League Heat Plot
league.out <- nma.league(fixed_effects_results,  
                         central.tdcy="median",
                         order = sucra.out$order,
                         log.scale =FALSE,low.colour = "springgreen4", mid.colour = "white",high.colour = "red", digits = 2)
league.out$heatplot + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave("league_SSRI90_cp.pdf", width = 10, height = 6)

#Forest Plot
sample_sizes <- aggregate(n ~ group, data = df_SSRI_90_cp, sum)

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
ggsave("forest_SSRI90_cp.pdf", width = 5, height = 5)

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
pdf("C v.s. inC_SSRI.90_cp.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
fe_model_fit <- nma.fit(fixed_effects_results,main = "Consistency Model")
inconsist_model_fit <- nma.fit(fe_inconsistency_results,main = "Inconsistency Model")
dev.off()
nma.compare(fe_model_fit, inconsist_model_fit, main = "Consistency Model vs. Inconsistency Model")


##### For SSRI.60
df_SSRI_60_cp<-df_cp[!is.na(df_cp$SSRI.60.),]
dich.slr <- data.prep(arm.data = df_SSRI_60_cp,
                      varname.t = "group",
                      varname.s = "study")


pdf("BUGnet_SSRI60_cp.pdf", width = 9, height = 6)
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
write.csv(network.char$network, "network_char_SSRI60_cp.csv", row.names = FALSE)
write.csv(network.char$intervention, "intervention_SSRI60_cp.csv", row.names = FALSE)
write.csv(network.char$comparison, "comparison_SSRI60_cp.csv", row.names = FALSE)

pdf("distri_SSRI60_cp.pdf", width = 16, height = 10)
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

#Assess model fit
pdf("F v.s. R_SSRI60_cp.pdf", width = 7.5, height = 4)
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
ggsave("sucra_SSRI60_cp.pdf", width = 7.5, height = 4)
#绘制排序概率图（rankogram）# 颜色越淡越好
sucra.out$rankogram +theme(axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1))


#League Heat Plot
league.out <- nma.league(random_effects_results,  
                         central.tdcy="median",
                         order = sucra.out$order,
                         log.scale =FALSE,low.colour = "springgreen4", mid.colour = "white",high.colour = "red", digits = 2)
league.out$heatplot + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave("league_SSRI60_cp.pdf", width = 9, height = 5.6)

#Forest Plot
sample_sizes <- aggregate(n ~ group, data = df_SSRI_60_cp, sum)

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
ggsave("forest_SSRI60_cp.pdf", width = 5, height = 4)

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
pdf("C v.s. inC_SSRI.60_cp.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
fe_model_fit <- nma.fit(fixed_effects_results,main = "Consistency Model")
inconsist_model_fit <- nma.fit(fe_inconsistency_results,main = "Inconsistency Model")
dev.off()
