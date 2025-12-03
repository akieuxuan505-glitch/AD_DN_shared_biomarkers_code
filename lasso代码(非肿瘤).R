library(tidyverse)    
library(broom)
library(glmnet)



# 读取表达矩阵和分类文件，指定第一列作为行名
x<-read.csv("GSE5281RF处理数据.csv",row.names = 1)
y<-read.csv("group5281lasso.csv",row.names = 1)

# 将读取的数据转换为矩阵形式，以便于后续的模型计算
x=as.matrix(x)
y=as.matrix(y)

# 设置随机种子以确保结果的可重复性
set.seed(66666)
#?cv.glmnet

# 使用交叉验证方法选择最佳LASSO模型参数
# type.measure = "mse" 表示使用均方误差作为模型评估指标
# nfolds = 5 表示5折交叉验证
# alpha = 1 表示LASSO回归（如果alpha = 0，表示Ridge回归）
cvfit=cv.glmnet(x,y,type.measure = "mse",nfolds = 5,alpha=1)
# 在plot(cvfit)前添加图形参数设置
par(cex.lab = 1.5,    # 坐标轴标签放大1.5倍
    cex.axis = 1.3,   # 坐标轴刻度文字放大1.3倍
    font.lab = 2,     # 坐标轴标签加粗（2=bold）
    family = "sans")  # 使用无衬线字体增强清晰度

# 绘制交叉验证图
plot(cvfit,
     #main = "LASSO Cross-Validation",  # 添加标题
     cex.main = 1.8,                   # 标题字体放大
     font.main = 2)                    # 标题加粗
# 绘制交叉验证结果图，展示不同lambda值对应的模型性能
#plot(cvfit)


# 查看交叉验证中计算出的最小lambda值（即对应最优模型）
cvfit$lambda.min

c(cvfit$lambda.min, cvfit$lambda.1se)

# 重新拟合LASSO模型，使用较大范围的lambda值
# family = "binomial" 表示因变量是二元分类变量
lasso<-glmnet(x,y,family="binomial",alpha=1,nlambda = 100)#family="binomial" 适用于二元离散因变量（binary）
# 设置新的图形窗口参数
dev.new()
par(cex.lab = 1.5,
    cex.axis = 1.3,
    font.lab = 2,
    family = "sans")

# 绘制系数路径图
plot(lasso, xvar = "lambda", 
     label = FALSE,
     #main = "LASSO Coefficient Path",  # 添加标题
     cex.main = 1.8,                  # 标题字体放大
     font.main = 2)                   # 标题加粗
# 绘制LASSO回归路径图，展示不同lambda值下系数的变化情况
plot(lasso,xvar="lambda",label=F) #lambda参数


# 提取对应最小lambda值下的模型系数
coef <- coef(lasso, s = cvfit$lambda.min)
# 找出非零系数对应的索引，筛选出有实际作用的基因
index <- which(coef != 0)
actCoef <- coef[index]
# 提取非零系数对应的基因名称及其系数值
lassoGene=row.names(coef)[index]
geneCoef=cbind(Gene=lassoGene, Coef=actCoef)
# 将提取的核心基因及其系数保存到CSV文件中
write.csv(geneCoef,"核心基因系数2.csv")
dev.off()
