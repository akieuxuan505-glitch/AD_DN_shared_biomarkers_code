rm(list = ls()) # 删除工作空间中所有的对象
setwd('C:\\Users\\9yt\\Desktop\\R+') # 设置工作路径
if(!dir.exists('./01_DEGs')){
  dir.create('./01_DEGs')
} # 判断该工作路径下是否存在名为01_DEGs的文件夹，如果不存在则创建，如果存在则pass
setwd('./01_DEGs/') # 设置路径到刚才新建的01_DEGs下

library(tidyverse)
library(limma)

train_data <- read.csv('C:\\Users\\9yt\\Desktop\\R+\\00_rawdata\\data_count.csv', check.names = F, row.names = 1)


# 分组信息
group <- read.csv('C:\\Users\\9yt\\Desktop\\R+\\00_rawdata\\data_group.csv')
table(group$group)
group$group <- factor(group$group, levels = c("disease","control")) 

# 分组矩阵design
design <- cbind(control = ifelse(group$group == "control", 1, 0), 
                disease = ifelse(group$group == "disease", 1, 0))

contrast.matrix <- makeContrasts(contrasts = 'disease-control', levels = design)

fit <- lmFit(train_data, design) # 构建拟合模型，用来描述train_data中的数据是如何与design中的变量相关联的
fit2 <- contrasts.fit(fit, contrast.matrix) # 拟合模型的对比。对比方式是之前构建的对比矩阵：contrast.matrix（即：比较拟合模型中不同分组条件下基因表达是否存在差异）
fit2 <- eBayes(fit2 , trend = TRUE) # 是一种贝叶斯统计方法，为了让模型的参数估计更加准确，使它们更接近真实值

tempOutput <- topTable(fit2, coef = 1, n = nrow(fit2), adjust="fdr")  # 将差异结果转换成数据框
tempOutput <- na.omit(tempOutput) ## 去掉数据中有NA的行或列

DEG <- tempOutput
DEG$change <- as.factor(ifelse(DEG$P.Value < 0.05 & abs(DEG$logFC) >= 0.5, 
                               ifelse(DEG$logFC > 0.5, 'Up', 'Down'), 'Not'))
DEG_write <- cbind(symbol = rownames(DEG), DEG)


sig_diff <- subset(DEG, DEG$P.Value < 0.05 & abs(DEG$logFC) >= 0.5)
sig_diff_write <- cbind(symbol = rownames(sig_diff), sig_diff)

write.csv(DEG_write, file = paste0('DEG_all.csv'))
write.csv(sig_diff_write, file = paste0('DEG_sig.csv'))


