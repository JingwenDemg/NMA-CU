######## AE #########
library(BUGSnet)

setwd("D:/2024/十四五/CSU数据初筛")
df<-read.csv("outcomes_AEs_RLs.csv")
df$study<-paste0(df$name," ",df$year)

# For AEs
df_AE<-df[!is.na(df$AEs),]
dich.slr <- data.prep(arm.data = df_AE,
                      varname.t = "group",
                      varname.s = "study")
pdf("BUGnet_df_AE.pdf", width = 9, height = 6)
net.plot(dich.slr, node.scale = 1.5, edge.scale=1,layout = "layout_in_circle", 
         node.colour = "orange",  edge.colour = "black",
         edge.lab.colour = "steelblue")
dev.off()
#Generate Network Characteristics via net.tab()
network.char <- net.tab(data = dich.slr,
                        outcome = "AEs",
                        N = "n", 
                        type.outcome = "binomial",
                        time = NULL)
network.char$network
network.char$intervention
network.char$comparison
write.csv(network.char$network, "network_char_AEs.csv", row.names = FALSE)
write.csv(network.char$intervention, "intervention_AEs.csv", row.names = FALSE)
write.csv(network.char$comparison, "comparison_AEs.csv", row.names = FALSE)

pdf("distri_AEs.pdf", width = 23, height = 12)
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
                                 outcome="AEs",
                                 N="n",
                                 reference="Loratadine",
                                 family="binomial",
                                 link="logit",
                                 effects="fixed")

random_effects_model <- nma.model(data=dich.slr,
                                  outcome="AEs",
                                  N="n",
                                  reference="Loratadine",
                                  family="binomial",
                                  link="logit",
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

#Assess model fit
pdf("F v.s. R_AEs.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
nma.fit(fixed_effects_results, main = "Fixed Effects Model" )
nma.fit(random_effects_results, main= "Random Effects Model")
dev.off()
#Results
#Sucra Plot
library(ggplot2)
#SUCRA越高越好
sucra.out <- nma.rank(fixed_effects_results, largerbetter=F, sucra.palette= "Set1")
sucra.out$sucraplot
ggsave("sucra_AEs.pdf", width = 7.5, height = 4)

#League Heat Plot
league.out <- nma.league(fixed_effects_results,  
                         central.tdcy="median",
                         order = sucra.out$order,
                         log.scale =TRUE,low.colour = "springgreen4", mid.colour = "white",high.colour = "red", digits = 2)
league.out$heatplot + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave("league_AEs.pdf", width = 18.5, height = 9)

#Forest Plot
sample_sizes <- aggregate(n ~ group, data = df_AE, sum)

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
ggsave("forest_AEs.pdf", width = 7, height = 6)

#Check inconsistency
fe_inconsistency_model <- nma.model(data=dich.slr,
                                    outcome="AEs",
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
pdf("C v.s. inC_AEs.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
fe_model_fit <- nma.fit(fixed_effects_results,main = "Consistency Model")
inconsist_model_fit <- nma.fit(fe_inconsistency_results,main = "Inconsistency Model")
dev.off()
nma.compare(fe_model_fit, inconsist_model_fit, main = "Consistency Model vs. Inconsistency Model")

# For AEs Grade.1..Mild
df_AE_1<-df[!is.na(df$Grade.1..Mild.),]

dich.slr <- data.prep(arm.data = df_AE_1,
                      varname.t = "group",
                      varname.s = "study")
pdf("BUGnet_df_AE1.pdf", width = 9, height = 6)
net.plot(dich.slr, node.scale = 1.5, edge.scale=1,layout = "layout_in_circle", 
         node.colour = "orange",  edge.colour = "black",
         edge.lab.colour = "steelblue")
dev.off()
#Generate Network Characteristics via net.tab()
network.char <- net.tab(data = dich.slr,
                        outcome = "Grade.1..Mild.",
                        N = "n", 
                        type.outcome = "binomial",
                        time = NULL)
network.char$network
network.char$intervention
network.char$comparison
write.csv(network.char$network, "network_char_AEs1.csv", row.names = FALSE)
write.csv(network.char$intervention, "intervention_AEs1.csv", row.names = FALSE)
write.csv(network.char$comparison, "comparison_AEs1.csv", row.names = FALSE)

pdf("distri_AEs1.pdf", width = 23, height = 12)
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
                                 outcome="Grade.1..Mild.",
                                 N="n",
                                 reference="Loratadine",
                                 family="binomial",
                                 link="logit",
                                 effects="fixed")

random_effects_model <- nma.model(data=dich.slr,
                                  outcome="Grade.1..Mild.",
                                  N="n",
                                  reference="Loratadine",
                                  family="binomial",
                                  link="logit",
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

#Assess model fit
pdf("F v.s. R_AEs1.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
nma.fit(fixed_effects_results, main = "Fixed Effects Model" )
nma.fit(random_effects_results, main= "Random Effects Model")
dev.off()
#Results
#Sucra Plot
library(ggplot2)
#SUCRA越高越好
sucra.out <- nma.rank(fixed_effects_results, largerbetter=F, sucra.palette= "Set1")
sucra.out$sucraplot
ggsave("sucra_AEs1.pdf", width = 7.5, height = 4)

#League Heat Plot
league.out <- nma.league(fixed_effects_results,  
                         central.tdcy="median",
                         order = sucra.out$order,
                         log.scale =TRUE,low.colour = "springgreen4", mid.colour = "white",high.colour = "red", digits = 2)
league.out$heatplot + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave("league_AEs1.pdf", width = 15.5, height = 8.5)

#Forest Plot
sample_sizes <- aggregate(n ~ group, data = df_AE_1, sum)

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
ggsave("forest_AEs1.pdf", width = 7, height = 6)

#Check inconsistency
fe_inconsistency_model <- nma.model(data=dich.slr,
                                    outcome="Grade.1..Mild.",
                                    N="n",
                                    reference="Loratadine",
                                    family="binomial",
                                    type = "inconsistency",
                                    link="logit",
                                    effects="fixed")

fe_inconsistency_results <- nma.run(fe_inconsistency_model,
                                    n.adapt=1000,
                                    n.burnin=1000,
                                    n.iter=10000)
pdf("C v.s. inC_AEs1.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
fe_model_fit <- nma.fit(fixed_effects_results,main = "Consistency Model")
inconsist_model_fit <- nma.fit(fe_inconsistency_results,main = "Inconsistency Model")
dev.off()
nma.compare(fe_model_fit, inconsist_model_fit, main = "Consistency Model vs. Inconsistency Model")


## For AEs Grade.2..Moderate.
df_AE_2<-df[!is.na(df$Grade.2..Moderate.),]

dich.slr <- data.prep(arm.data = df_AE_2,
                      varname.t = "group",
                      varname.s = "study")
pdf("BUGnet_df_AE2.pdf", width = 9, height = 6)
net.plot(dich.slr, node.scale = 1.5, edge.scale=1,layout = "layout_in_circle", 
         node.colour = "orange",  edge.colour = "black",
         edge.lab.colour = "steelblue")
dev.off()
#Generate Network Characteristics via net.tab()
network.char <- net.tab(data = dich.slr,
                        outcome = "Grade.2..Moderate.",
                        N = "n", 
                        type.outcome = "binomial",
                        time = NULL)
network.char$network
network.char$intervention
network.char$comparison
write.csv(network.char$network, "network_char_AEs2.csv", row.names = FALSE)
write.csv(network.char$intervention, "intervention_AEs2.csv", row.names = FALSE)
write.csv(network.char$comparison, "comparison_AEs2.csv", row.names = FALSE)

pdf("distri_AEs2.pdf", width = 23, height = 12)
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
                                 outcome="Grade.2..Moderate.",
                                 N="n",
                                 reference="Loratadine",
                                 family="binomial",
                                 link="logit",
                                 effects="fixed")

random_effects_model <- nma.model(data=dich.slr,
                                  outcome="Grade.2..Moderate.",
                                  N="n",
                                  reference="Loratadine",
                                  family="binomial",
                                  link="logit",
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

#Assess model fit
pdf("F v.s. R_AEs2.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
nma.fit(fixed_effects_results, main = "Fixed Effects Model" )
nma.fit(random_effects_results, main= "Random Effects Model")
dev.off()
#Results
#Sucra Plot
library(ggplot2)
#SUCRA越高越好
sucra.out <- nma.rank(fixed_effects_results, largerbetter=F, sucra.palette= "Set1")
sucra.out$sucraplot
ggsave("sucra_AEs2.pdf", width = 7.5, height = 4)

#League Heat Plot
league.out <- nma.league(fixed_effects_results,  
                         central.tdcy="median",
                         order = sucra.out$order,
                         log.scale =TRUE,low.colour = "springgreen4", mid.colour = "white",high.colour = "red", digits = 2)
league.out$heatplot + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave("league_AEs2.pdf", width = 15.5, height = 8.5)

#Forest Plot
sample_sizes <- aggregate(n ~ group, data = df_AE_2, sum)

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
ggsave("forest_AEs2.pdf", width = 7, height = 6)

#Check inconsistency
fe_inconsistency_model <- nma.model(data=dich.slr,
                                    outcome="Grade.2..Moderate.",
                                    N="n",
                                    reference="Loratadine",
                                    family="binomial",
                                    type = "inconsistency",
                                    link="logit",
                                    effects="fixed")

fe_inconsistency_results <- nma.run(fe_inconsistency_model,
                                    n.adapt=1000,
                                    n.burnin=1000,
                                    n.iter=10000)
pdf("C v.s. inC_AEs2.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
fe_model_fit <- nma.fit(fixed_effects_results,main = "Consistency Model")
inconsist_model_fit <- nma.fit(fe_inconsistency_results,main = "Inconsistency Model")
dev.off()
nma.compare(fe_model_fit, inconsist_model_fit, main = "Consistency Model vs. Inconsistency Model")


### For recurrence
# For AEs Grade.1..Mild
df_RLs<-df[!is.na(df$Number.of.Recurrence),]
df_RLs$随访总人数 <- ifelse(is.na(df_RLs$随访总人数), df_RLs$n, df_RLs$随访总人数)
dich.slr <- data.prep(arm.data = df_RLs,
                      varname.t = "group",
                      varname.s = "study")
pdf("BUGnet_df_RLs.pdf", width = 9, height = 6)
net.plot(dich.slr, node.scale = 1.5, edge.scale=1,layout = "layout_in_circle", 
         node.colour = "orange",  edge.colour = "black",
         edge.lab.colour = "steelblue")
dev.off()
#Generate Network Characteristics via net.tab()
network.char <- net.tab(data = dich.slr,
                        outcome = "Number.of.Recurrence",
                        N = "随访总人数", 
                        type.outcome = "binomial",
                        time = NULL)
network.char$network
network.char$intervention
network.char$comparison
write.csv(network.char$network, "network_char_RLs.csv", row.names = FALSE)
write.csv(network.char$intervention, "intervention_RLs.csv", row.names = FALSE)
write.csv(network.char$comparison, "comparison_RLs.csv", row.names = FALSE)

pdf("distri_RLs.pdf", width = 23, height = 12)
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
                                 outcome="Number.of.Recurrence",
                                 N="随访总人数",
                                 reference="Loratadine",
                                 family="binomial",
                                 link="logit",
                                 effects="fixed")

random_effects_model <- nma.model(data=dich.slr,
                                  outcome="Number.of.Recurrence",
                                  N="随访总人数",
                                  reference="Loratadine",
                                  family="binomial",
                                  link="logit",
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

#Assess model fit
pdf("F v.s. R_RLs.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
nma.fit(fixed_effects_results, main = "Fixed Effects Model" )
nma.fit(random_effects_results, main= "Random Effects Model")
dev.off()
#Results
#Sucra Plot
library(ggplot2)
#SUCRA越高越好
sucra.out <- nma.rank(fixed_effects_results, largerbetter=F, sucra.palette= "Set1")
sucra.out$sucraplot
ggsave("sucra_RLs.pdf", width = 7.5, height = 4)

#League Heat Plot
league.out <- nma.league(fixed_effects_results,  
                         central.tdcy="median",
                         order = sucra.out$order,
                         log.scale =TRUE,low.colour = "springgreen4", mid.colour = "white",high.colour = "red", digits = 2)
league.out$heatplot + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave("league_RLs.pdf", width = 15.5, height = 8.5)

#Forest Plot
sample_sizes <- aggregate(n ~ group, data = df_RLs, sum)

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
    hjust = 3, vjust = 0.5, size = 3, color = "blue"
  )
ggsave("forest_RLs.pdf", width = 6, height = 5.5)

#Check inconsistency
fe_inconsistency_model <- nma.model(data=dich.slr,
                                    outcome="Number.of.Recurrence",
                                    N="随访总人数",
                                    reference="Loratadine",
                                    family="binomial",
                                    type = "inconsistency",
                                    link="logit",
                                    effects="fixed")

fe_inconsistency_results <- nma.run(fe_inconsistency_model,
                                    n.adapt=1000,
                                    n.burnin=1000,
                                    n.iter=10000)
pdf("C v.s. inC_RLs.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
fe_model_fit <- nma.fit(fixed_effects_results,main = "Consistency Model")
inconsist_model_fit <- nma.fit(fe_inconsistency_results,main = "Inconsistency Model")
dev.off()
nma.compare(fe_model_fit, inconsist_model_fit, main = "Consistency Model vs. Inconsistency Model")


### For long follow-up
df_RLs<-df[!is.na(df$Number.of.Recurrence),]
df_RLs$随访总人数 <- ifelse(is.na(df_RLs$随访总人数), df_RLs$n, df_RLs$随访总人数)
df_RLs1<-df_RLs[!is.na(df_RLs$Follow.up.duration..weeks.),]

median(df_RLs1$Follow.up.duration..weeks.)

df_RLs_long<-df_RLs1[df_RLs1$Follow.up.duration..weeks.>12,]

dich.slr <- data.prep(arm.data = df_RLs_long,
                      varname.t = "group",
                      varname.s = "study")
pdf("BUGnet_df_RLs_long.pdf", width = 9, height = 6)
net.plot(dich.slr, node.scale = 1.5, edge.scale=1,layout = "layout_in_circle", 
         node.colour = "orange",  edge.colour = "black",
         edge.lab.colour = "steelblue")
dev.off()
#Generate Network Characteristics via net.tab()
network.char <- net.tab(data = dich.slr,
                        outcome = "Number.of.Recurrence",
                        N = "随访总人数", 
                        type.outcome = "binomial",
                        time = NULL)
network.char$network
network.char$intervention
network.char$comparison
write.csv(network.char$network, "network_char_RLs_long.csv", row.names = FALSE)
write.csv(network.char$intervention, "intervention_RLs_long.csv", row.names = FALSE)
write.csv(network.char$comparison, "comparison_RLs_long.csv", row.names = FALSE)

pdf("distri_RLs_long.pdf", width = 13, height = 12)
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
                                 outcome="Number.of.Recurrence",
                                 N="随访总人数",
                                 reference="Loratadine",
                                 family="binomial",
                                 link="logit",
                                 effects="fixed")

random_effects_model <- nma.model(data=dich.slr,
                                  outcome="Number.of.Recurrence",
                                  N="随访总人数",
                                  reference="Loratadine",
                                  family="binomial",
                                  link="logit",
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

#Assess model fit
pdf("F v.s. R_RLs_long.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
nma.fit(fixed_effects_results, main = "Fixed Effects Model" )
nma.fit(random_effects_results, main= "Random Effects Model")
dev.off()
#Results
#Sucra Plot
library(ggplot2)
#SUCRA越高越好
sucra.out <- nma.rank(fixed_effects_results, largerbetter=F, sucra.palette= "Set1")
sucra.out$sucraplot
ggsave("sucra_RLs_long.pdf", width = 7.5, height = 4)

#League Heat Plot
league.out <- nma.league(fixed_effects_results,  
                         central.tdcy="median",
                         order = sucra.out$order,
                         log.scale =TRUE,low.colour = "springgreen4", mid.colour = "white",high.colour = "red", digits = 2)
league.out$heatplot + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave("league_RLs_long.pdf", width = 10.5, height = 5.5)

#Forest Plot
sample_sizes <- aggregate(n ~ group, data = df_RLs_long, sum)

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
    hjust = 3, vjust = 0.5, size = 3, color = "blue"
  )
ggsave("forest_RLs_long.pdf", width = 6, height = 5.5)

#Check inconsistency
fe_inconsistency_model <- nma.model(data=dich.slr,
                                    outcome="Number.of.Recurrence",
                                    N="随访总人数",
                                    reference="Loratadine",
                                    family="binomial",
                                    type = "inconsistency",
                                    link="logit",
                                    effects="fixed")

fe_inconsistency_results <- nma.run(fe_inconsistency_model,
                                    n.adapt=1000,
                                    n.burnin=1000,
                                    n.iter=10000)
pdf("C v.s. inC_RLs_long.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
fe_model_fit <- nma.fit(fixed_effects_results,main = "Consistency Model")
inconsist_model_fit <- nma.fit(fe_inconsistency_results,main = "Inconsistency Model")
dev.off()
nma.compare(fe_model_fit, inconsist_model_fit, main = "Consistency Model vs. Inconsistency Model")


### For short follow-up

# For AEs Grade.1..Mild
df_RLs<-df[!is.na(df$Number.of.Recurrence),]
df_RLs$随访总人数 <- ifelse(is.na(df_RLs$随访总人数), df_RLs$n, df_RLs$随访总人数)
df_RLs1<-df_RLs[!is.na(df_RLs$Follow.up.duration..weeks.),]

median(df_RLs1$Follow.up.duration..weeks.)

df_RLs_short<-df_RLs1[df_RLs1$Follow.up.duration..weeks.<=12,]

dich.slr <- data.prep(arm.data = df_RLs_short,
                      varname.t = "group",
                      varname.s = "study")
pdf("BUGnet_df_RLs_short.pdf", width = 9, height = 6)
net.plot(dich.slr, node.scale = 1.5, edge.scale=1,layout = "layout_in_circle", 
         node.colour = "orange",  edge.colour = "black",
         edge.lab.colour = "steelblue")
dev.off()
#Generate Network Characteristics via net.tab()
network.char <- net.tab(data = dich.slr,
                        outcome = "Number.of.Recurrence",
                        N = "随访总人数", 
                        type.outcome = "binomial",
                        time = NULL)
network.char$network
network.char$intervention
network.char$comparison
write.csv(network.char$network, "network_char_RLs_short.csv", row.names = FALSE)
write.csv(network.char$intervention, "intervention_RLs_short.csv", row.names = FALSE)
write.csv(network.char$comparison, "comparison_RLs_short.csv", row.names = FALSE)

pdf("distri_RLs_short.pdf", width = 12, height = 12)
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
                                 outcome="Number.of.Recurrence",
                                 N="随访总人数",
                                 reference="Loratadine",
                                 family="binomial",
                                 link="logit",
                                 effects="fixed")

random_effects_model <- nma.model(data=dich.slr,
                                  outcome="Number.of.Recurrence",
                                  N="随访总人数",
                                  reference="Loratadine",
                                  family="binomial",
                                  link="logit",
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

#Assess model fit
pdf("F v.s. R_RLs_short.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
nma.fit(fixed_effects_results, main = "Fixed Effects Model" )
nma.fit(random_effects_results, main= "Random Effects Model")
dev.off()
#Results
#Sucra Plot
library(ggplot2)
#SUCRA越高越好
sucra.out <- nma.rank(fixed_effects_results, largerbetter=F, sucra.palette= "Set1")
sucra.out$sucraplot
ggsave("sucra_RLs_short.pdf", width = 7.5, height = 4)

#League Heat Plot
league.out <- nma.league(fixed_effects_results,  
                         central.tdcy="median",
                         order = sucra.out$order,
                         log.scale =TRUE,low.colour = "springgreen4", mid.colour = "white",high.colour = "red", digits = 2)
league.out$heatplot + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave("league_RLs_short.pdf", width = 13.5, height = 7.5)

#Forest Plot
sample_sizes <- aggregate(n ~ group, data = df_RLs_short, sum)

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
    hjust = 3, vjust = 0.5, size = 3, color = "blue"
  )
ggsave("forest_RLs_short.pdf", width = 6, height = 5.5)

#Check inconsistency
fe_inconsistency_model <- nma.model(data=dich.slr,
                                    outcome="Number.of.Recurrence",
                                    N="随访总人数",
                                    reference="Loratadine",
                                    family="binomial",
                                    type = "inconsistency",
                                    link="logit",
                                    effects="fixed")

fe_inconsistency_results <- nma.run(fe_inconsistency_model,
                                    n.adapt=1000,
                                    n.burnin=1000,
                                    n.iter=10000)
pdf("C v.s. inC_RLs_short.pdf", width = 7.5, height = 4)
par(mfrow = c(1,2))
fe_model_fit <- nma.fit(fixed_effects_results,main = "Consistency Model")
inconsist_model_fit <- nma.fit(fe_inconsistency_results,main = "Inconsistency Model")
dev.off()
nma.compare(fe_model_fit, inconsist_model_fit, main = "Consistency Model vs. Inconsistency Model")


