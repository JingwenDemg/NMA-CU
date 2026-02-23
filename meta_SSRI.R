library(netmeta)
setwd("D:/user/Downloads/CSU数据初筛")

library(tidyverse)
#df<-read.csv("meta_all2.csv")
df<-read.csv("outcomes2.csv")
df$study<-paste0(df$name,"_",df$year)

# For SSRI.90
p1 <- pairwise(group, SSRI.90., n, studlab = study,
               data = df, sm = "RR")

netmetaX<-netmeta(p1,
                  comb.fixed = FALSE,
                  comb.random = TRUE)

decomp.design(netmetaX)
pdf("funnel_SSRI90.pdf", width = 8, height = 5)
funnel(netmetaX, order = "Loratadine")
dev.off()
metabias(netmetaX,  order = "Loratadine",method.bias="Egger")


pdf("net_SSRI90.pdf", width = 9, height = 6)
netgraph(netmetaX,
         start ="circle", 
         cex = 1, 
         col = "black", 
         plastic = FALSE, 
         points = TRUE,
         col.points = "#228B22", #"steelblue"
         cex.points =15*sqrt(n.trts/max(n.trts)),
         thickness = "number.of.studies", 
         lwd.max = 12, 
         lwd.min = 1, 
         multiarm = F)
dev.off()

pdf("forest_SRI90.pdf", width = 9, height = 6)
forest(netmetaX, 
       ref = "Loratadine", 
       pooled = "random", 
       digits = 2, 
       col.square = "#DA70D6",##DA70D6
       smlab = "Random effects model", 
       label.left = "Favors citalopram",
       label.right = "Favors the other", 
       leftlabs = "Efficacy", 
       drop = TRUE,
       sortvar = -TE) # or “-TE” for descending order
dev.off()
league <- netleague(netmetaX, 
                    backtransf = TRUE, 
                    direct = FALSE, 
                    fixed = FALSE, 
                    digits =2, 
                    bracket = "(",
                    separator = " to ")
league
netrank(netmetaX, small.values = "good")

# For SSRI.70
p2 <- pairwise(group, SSRI.70., n, studlab = study,
               data = df, sm = "RR")

netmetaX<-netmeta(p2,
                  comb.fixed = FALSE,
                  comb.random = TRUE)
pdf("net_SSRI70.pdf", width = 9, height = 6)
netgraph(netmetaX,
         start ="circle", 
         cex = 1, 
         col = "black", 
         plastic = FALSE, 
         points = TRUE,
         col.points = "#228B22", #"steelblue"
         cex.points =15*sqrt(n.trts/max(n.trts)),
         thickness = "number.of.studies", 
         lwd.max = 12, 
         lwd.min = 1, 
         multiarm = F)
dev.off()

pdf("forest_SRI70.pdf", width = 9, height = 6)
forest(netmetaX, 
       ref = "Loratadine", 
       pooled = "random", 
       digits = 2, 
       col.square = "#DA70D6",##DA70D6
       smlab = "Random effects model", 
       label.left = "Favors citalopram",
       label.right = "Favors the other", 
       leftlabs = "Efficacy", 
       drop = TRUE,
       sortvar = -TE) # or “-TE” for descending order
dev.off()
league <- netleague(netmetaX, 
                    backtransf = TRUE, 
                    direct = FALSE, 
                    fixed = FALSE, 
                    digits =2, 
                    bracket = "(",
                    separator = " to ")
league
netrank(netmetaX, small.values = "good")

# For SSRI.60
p3 <- pairwise(group, SSRI.60., n, studlab = study,
               data = df, sm = "RR")

netmetaX<-netmeta(p3,
                  comb.fixed = FALSE,
                  comb.random = TRUE)
decomp.design(netmetaX)
pdf("funnel_SSRI60.pdf", width = 8, height = 5)
funnel(netmetaX, order = "Loratadine")
dev.off()
metabias(netmetaX,  order = "Loratadine",method.bias="Egger")


pdf("net_SSRI60.pdf", width = 9, height = 6)
netgraph(netmetaX,
         start ="circle", 
         cex = 1, 
         col = "black", 
         plastic = FALSE, 
         points = TRUE,
         col.points = "#228B22", #"steelblue"
         cex.points =15*sqrt(n.trts/max(n.trts)),
         thickness = "number.of.studies", 
         lwd.max = 12, 
         lwd.min = 1, 
         multiarm = F)
dev.off()

pdf("forest_SRI60_1.pdf", width = 9, height = 6)
forest(netmetaX, 
       ref = "Loratadine", 
       pooled = "random", 
       digits = 2, 
       col.square = "#DA70D6",##DA70D6
       smlab = "Random effects model", 
       label.left = "Favors citalopram",
       label.right = "Favors the other", 
       leftlabs = "Efficacy", 
       drop = TRUE,
       sortvar = -TE) # or “-TE” for descending order
dev.off()

league <- netleague(netmetaX, 
                    backtransf = TRUE, 
                    direct = FALSE, 
                    fixed = FALSE, 
                    digits =2, 
                    bracket = "(",
                    separator = " to ")
league
netrank(netmetaX, small.values = "good")

# For TSS
p4 <- pairwise(group, SSRI.70., n, studlab = study,
               data = df, sm = "RR")

netmetaX<-netmeta(p4,
                  comb.fixed = FALSE,
                  comb.random = TRUE)
pdf("net_SSRI70.pdf", width = 9, height = 6)
netgraph(netmetaX,
         start ="circle", 
         cex = 1, 
         col = "black", 
         plastic = FALSE, 
         points = TRUE,
         col.points = "#228B22", #"steelblue"
         cex.points =15*sqrt(n.trts/max(n.trts)),
         thickness = "number.of.studies", 
         lwd.max = 12, 
         lwd.min = 1, 
         multiarm = F)
dev.off()

pdf("forest_SRI70.pdf", width = 9, height = 6)
forest(netmetaX, 
       ref = "Cetirizine", 
       pooled = "random", 
       digits = 2, 
       col.square = "#DA70D6",##DA70D6
       smlab = "Random effects model", 
       label.left = "Favors citalopram",
       label.right = "Favors the other", 
       leftlabs = "Efficacy", 
       drop = TRUE,
       sortvar = -TE) # or “-TE” for descending order
dev.off()
league <- netleague(netmetaX, 
                    backtransf = TRUE, 
                    direct = FALSE, 
                    fixed = FALSE, 
                    digits =2, 
                    bracket = "(",
                    separator = " to ")
league
netrank(netmetaX, small.values = "good")

# For SSRI.90 short
df_SSRI_90<-df[!is.na(df$SSRI.90.),]
df_SSRI_90_short<-df_SSRI_90[df_SSRI_90$time<=5,]
p5 <- pairwise(group, SSRI.90., n, studlab = study,
               data = df_SSRI_90_short, sm = "RR")

netmetaX<-netmeta(p5,
                  comb.fixed = FALSE,
                  comb.random = TRUE)
decomp.design(netmetaX)
pdf("funnel_SSRI90_short.pdf", width = 8, height = 5)
funnel(netmetaX, order = "Loratadine")
dev.off()
metabias(netmetaX,  order = "Loratadine",method.bias="Egger")

pdf("net_SSRI90_short.pdf", width = 9, height = 6)
netgraph(netmetaX,
         start ="circle", 
         cex = 1, 
         col = "black", 
         plastic = FALSE, 
         points = TRUE,
         col.points = "#228B22", #"steelblue"
         cex.points =15*sqrt(n.trts/max(n.trts)),
         thickness = "number.of.studies", 
         lwd.max = 12, 
         lwd.min = 1, 
         multiarm = F)
dev.off()

pdf("forest_SRI90_short.pdf", width = 9, height = 6)
forest(netmetaX, 
       ref = "Loratadine", 
       pooled = "random", 
       digits = 2, 
       col.square = "#DA70D6",##DA70D6
       smlab = "Random effects model", 
       label.left = "Favors citalopram",
       label.right = "Favors the other", 
       leftlabs = "Efficacy", 
       drop = TRUE,
       sortvar = -TE) # or “-TE” for descending order
dev.off()
league <- netleague(netmetaX, 
                    backtransf = TRUE, 
                    direct = FALSE, 
                    fixed = FALSE, 
                    digits =2, 
                    bracket = "(",
                    separator = " to ")
league
netrank(netmetaX, small.values = "good")

# For SSRI.60 short
df_SSRI_60<-df[!is.na(df$SSRI.60.),]
df_SSRI_60_short<-df_SSRI_60[df_SSRI_60$time<=5,]
p6 <- pairwise(group, SSRI.60., n, studlab = study,
               data = df_SSRI_60_short, sm = "RR")

netmetaX<-netmeta(p6,
                  comb.fixed = FALSE,
                  comb.random = TRUE)
decomp.design(netmetaX)
pdf("funnel_SSRI60_short.pdf", width = 8, height = 5)
funnel(netmetaX, order = "Loratadine")
dev.off()
metabias(netmetaX,  order = "Loratadine",method.bias="Egger")

pdf("net_SSRI60_short.pdf", width = 9, height = 6)
netgraph(netmetaX,
         start ="circle", 
         cex = 1, 
         col = "black", 
         plastic = FALSE, 
         points = TRUE,
         col.points = "#228B22", #"steelblue"
         cex.points =15*sqrt(n.trts/max(n.trts)),
         thickness = "number.of.studies", 
         lwd.max = 12, 
         lwd.min = 1, 
         multiarm = F)
dev.off()

pdf("forest_SRI60_short.pdf", width = 9, height = 6)
forest(netmetaX, 
       ref = "Loratadine", 
       pooled = "random", 
       digits = 2, 
       col.square = "#DA70D6",##DA70D6
       smlab = "Random effects model", 
       label.left = "Favors citalopram",
       label.right = "Favors the other", 
       leftlabs = "Efficacy", 
       drop = TRUE,
       sortvar = -TE) # or “-TE” for descending order
dev.off()
league <- netleague(netmetaX, 
                    backtransf = TRUE, 
                    direct = FALSE, 
                    fixed = FALSE, 
                    digits =2, 
                    bracket = "(",
                    separator = " to ")
league
netrank(netmetaX, small.values = "good")


# For AEs
df<-read.csv("outcomes_AEs_RLs.csv")
df$study<-paste0(df$name," ",df$year)

# For AEs
df_AE<-df[!is.na(df$AEs),]
p7 <- pairwise(group, AEs, n, studlab = study,
               data = df_AE, sm = "OR")

netmetaX<-netmeta(p7,
                  comb.fixed = FALSE,
                  comb.random = TRUE)
pdf("net_AEs.pdf", width = 9, height = 6)
netgraph(netmetaX,
         start ="circle", 
         cex = 1, 
         col = "black", 
         plastic = FALSE, 
         points = TRUE,
         col.points = "#228B22", #"steelblue"
         cex.points =15*sqrt(n.trts/max(n.trts)),
         thickness = "number.of.studies", 
         lwd.max = 12, 
         lwd.min = 1, 
         multiarm = F)
dev.off()

decomp.design(netmetaX)
pdf("funnel_AES.pdf", width = 8, height = 5)
funnel(netmetaX, order = "Loratadine")
dev.off()
metabias(netmetaX,  order = "Loratadine",method.bias="Egger")

pdf("forest_AEs.pdf", width = 9, height = 6)
forest(netmetaX, 
       ref = "Loratadine", 
       pooled = "random", 
       digits = 2, 
       col.square = "#DA70D6",##DA70D6
       smlab = "Random effects model", 
       label.left = "Favors the other",
       label.right = "Favors Loratadine", 
       leftlabs = "Efficacy", 
       drop = TRUE,
       sortvar = TE) # or “-TE” for descending order
dev.off()
league <- netleague(netmetaX, 
                    backtransf = TRUE, 
                    direct = FALSE, 
                    fixed = FALSE, 
                    digits =2, 
                    bracket = "(",
                    separator = " to ")
league
netrank(netmetaX, small.values = "good")

# For AEs 1级
df_AE_1<-df[!is.na(df$Grade.1..Mild.),]
p8 <- pairwise(group, Grade.1..Mild., n, studlab = study,
               data = df_AE_1, sm = "OR")

netmetaX<-netmeta(p8,
                  comb.fixed = FALSE,
                  comb.random = TRUE)
pdf("net_AEs1.pdf", width = 9, height = 6)
netgraph(netmetaX,
         start ="circle", 
         cex = 1, 
         col = "black", 
         plastic = FALSE, 
         points = TRUE,
         col.points = "#228B22", #"steelblue"
         cex.points =15*sqrt(n.trts/max(n.trts)),
         thickness = "number.of.studies", 
         lwd.max = 12, 
         lwd.min = 1, 
         multiarm = F)
dev.off()

pdf("forest_AEs1.pdf", width = 9, height = 6)
forest(netmetaX, 
       ref = "Loratadine", 
       pooled = "random", 
       digits = 2, 
       col.square = "#DA70D6",##DA70D6
       smlab = "Random effects model", 
       label.left = "Favors the other",
       label.right = "Favors Loratadine", 
       leftlabs = "Efficacy", 
       drop = TRUE,
       sortvar = TE) # or “-TE” for descending order
dev.off()
league <- netleague(netmetaX, 
                    backtransf = TRUE, 
                    direct = FALSE, 
                    fixed = FALSE, 
                    digits =2, 
                    bracket = "(",
                    separator = " to ")
league
netrank(netmetaX, small.values = "good")