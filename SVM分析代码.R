
##设置工作路径

##安装相应的包
library(tidyverse)
library(glmnet)
source('msvmRFE.R')   #网盘自己下载，放在自己的工作路径下
library(VennDiagram)
#BiocManager::install("sigFeature")
library(sigFeature)
library(e1071)
library(caret)
library(randomForest)


##读取文件
input <- read.csv("GSE5281SVM处理数据.csv",row.names = 1)

##下面开始正式分析
###采用五折交叉验证
svmRFE(input, k = 5, halve.above = 100)

nfold = 5
nrows = nrow(input)
folds = rep(1:nfold, len=nrows)[sample(nrows)]
folds = lapply(1:nfold, function(x) which(folds == x))
results = lapply(folds, svmRFE.wrap, input, k=5, halve.above=100)

# #查看主要变量
top.features = WriteFeatures(results, input, save=F)
head(top.features)

#把SVM-REF找到的特征保存到文件
#write.csv(top.features,"5281feature_svm.csv")

##变量越多，实际越长
##只用20变量个简单示范一下，大概运行2分钟

featsweep = lapply(1:35, FeatSweep.wrap, results, input) 

#save(featsweep,file = "result.RData")
#load("result.RData")
#画图
# 在绘图代码前添加图形参数设置
par(mar = c(5,5,4,2) + 0.1,  # 增大边距
    cex.axis = 1.5,          # 坐标轴刻度文字放大1.5倍
    cex.lab = 1.8,           # 坐标轴标签放大1.8倍
    font.lab = 2,            # 标签加粗（2=bold）
    cex.main = 2,            # 标题放大2倍
    font.main = 2,           # 标题加粗
    lwd = 2)                 # 线条加粗

no.info = min(prop.table(table(input[,1])))
errors = sapply(featsweep, function(x) ifelse(is.null(x), NA, x$error))

#绘制错误率图形
PlotErrors(errors, no.info=no.info) 

#绘制准确率图形  
Plotaccuracy(1-errors,no.info=no.info) 



# 图中红色圆圈所在的位置，即错误率最低点
which.min(errors)

##保存核心基因集
top<-top.features[1:which.min(errors), "FeatureName"]

write.csv(top,"5281筛选的核心基因.csv")



