# 加载必要的R包
library(rms)# 提供回归建模、校准图、C-index等函数
library(rmda)
library(Hmisc)
library(glmnet)
library(pROC)
library(ggsci)

# # 设置工作目录
# 
# # 读取数据文件
# rt=read.csv("5281诺莫图输入.csv",row.names = 1)
# rt=read.csv("GSE30528诺莫输入.csv",row.names = 1)
# rt=read.csv("GSE48350诺莫输入.csv",row.names = 1)
# rt=read.csv("GSE28146诺莫输入.csv",row.names = 1)
# 
# 
# 
# # 使用Hmisc包的datadist函数计算变量的分布信息
# ddist=datadist(rt)
# options(datadist="ddist")
# 
# # 构建逻辑回归模型（logistic regression model）
# # 'Type'是因变量（通常是二分类变量），后面是自变量（即多个基因）
# lrmModel=lrm(Type~TUBB+VCAN, data=rt, x=T, y=T)
# # 创建Nomogram（列线图），显示逻辑回归模型的结果
# # 'fun=plogis'指定使用逻辑函数将线性预测转换为概率
# # 'fun.at'定义了概率轴上的刻度点
# nomo=nomogram(lrmModel, fun=plogis,
#               fun.at=c(0.0001,0.1,0.3,0.6,0.9,0.99),
#               lp=F, funlabel="Nomogram")
# 
# 
# #pdf("诺莫图.pdf", width=8, height=6)
# # 绘制Nomogram，调整坐标轴标签的字体大小
# plot(nomo, cex.axis=0.8)
# 
# dev.off()
# 
# library(rms)
# 
# # 读取数据（假设数据格式正确）
# rt <- read.csv("5281诺莫图输入.csv", row.names = 1)
# 
# # 计算变量的分布信息
# ddist <- datadist(rt)
# options(datadist = "ddist")
# 
# # 构建逻辑回归模型
# lrmModel <- lrm(Type ~ TUBB + VCAN, data = rt, x = TRUE, y = TRUE)
# 
# # 创建诺莫图（不显示概率轴，直接显示线性预测值）
# nomo <- nomogram(
#   lrmModel,
#   lp = TRUE,         # 强制显示线性预测值（Linear Predictor）
#   fun = NULL,        # 移除概率转换函数
#   funlabel = "Linear Predictor",  # 设置标签
#   lp.at = seq(-4, 4, by = 1)      # 自定义线性预测轴范围
# )
# 
# # 设置图形参数（符合论文格式）
# #pdf("诺莫图.pdf", width = 8, height = 6, useDingbats = FALSE)
# par(mar = c(5, 4, 2, 2) + 0.1)  # 调整边距
# 
# # 绘制诺莫图并优化样式
# plot(nomo,
#      cex.axis = 0.8,      # 坐标轴字体大小
#      cex.lab = 1.0,       # 变量名字体大小
#      lmgp = 0.3,          # 刻度线与坐标轴的距离
#      col.grid = gray(0.8),# 网格线颜色
#      xfrac = 0.2,         # 变量名区域占比
#      lwd = 1.5            # 线条粗细
# )
# 
# dev.off()



library(rms)

# 读取数据
rt <- read.csv("30529诺莫输入.csv", row.names = 1)
rt <- read.csv("5281诺莫图输入.csv", row.names = 1)
rt=read.csv("GSE30528诺莫输入.csv",row.names = 1)
rt=read.csv("GSE48350诺莫输入.csv",row.names = 1)
rt=read.csv("GSE28146诺莫输入.csv",row.names = 1)
rt=read.csv("GSE30122验证集.csv",row.names = 1)
rt=read.csv("GSE33000验证集.csv",row.names = 1)
# 计算变量的分布信息
ddist <- datadist(rt)
options(datadist = "ddist")

# 构建逻辑回归模型
lrmModel <- lrm(Type ~ TUBB + VCAN, data = rt, x = TRUE, y = TRUE)

# ------------------------- 关键修改点 -------------------------
# 动态获取线性预测值的实际范围
lp_values <- predict(lrmModel, type = "lp")  # 获取所有样本的线性预测值
lp_min <- floor(min(lp_values))              # 向下取整最小值
lp_max <- ceiling(max(lp_values))            # 向上取整最大值
lp_step <- ifelse((lp_max - lp_min) > 5, 2, 1)  # 根据范围调整刻度间隔

# 创建诺莫图（自动适配范围）
nomo <- nomogram(
  lrmModel,
  lp = TRUE,
  fun = NULL,
  funlabel = "Linear Predictor",
  lp.at = seq(lp_min, lp_max, by = lp_step)  # 动态设置刻度范围
)
# ------------------------------------------------------------

# 设置图形参数（优化显示效果）
#pdf("诺莫图_优化版30528.pdf", width = 10, height = 7, useDingbats = FALSE)  # 增大画布尺寸
par(mar = c(5, 6, 2, 2) + 0.1)  # 增加左侧边距防止变量名重叠

# 绘制诺莫图
plot(nomo,
     cex.axis = 1.2,       # 增大坐标轴字体
     cex.lab = 20,        # 增大变量名字体
     lmgp = 0.5,           # 增加刻度线与轴的距离
     col.grid = gray(0.9), # 更浅的网格线
     xfrac = 0.25,         # 增大变量名区域占比
     lwd = 5,              # 加粗线条
     tcl = -0.3            # 加长刻度线
)

dev.off()








# 计算每个样本的Nomogram风险得分，即逻辑回归模型的预测概率
nomoRisk=predict(lrmModel, type="fitted")
# 将风险得分与原始数据表格合并，并添加表头
outTab=cbind(rt, Nomogram=nomoRisk)
outTab=rbind(id=colnames(outTab), outTab)
# 将结果保存为文本文件
#write.table(outTab, file="30529模型评分.txt", sep="\t", quote=F, col.names=F)

# 校准图，评估模型的预测概率与实际观察到的结果之间的吻合度
cali=calibrate(lrmModel, method="boot", B=1000)

# 绘制校准图，指定x轴为预测概率，y轴为实际概率
plot(cali,
     xlab="Predicted probability",
     ylab="Actual probability", sub=F)

{# 计算C-index，用于评估模型的区分能力
  cindex=rcorrcens(Type~predict(lrmModel),data=rt)
  # 计算C-index的标准误
  se=cindex[,"SD"]/2
  # 格式化输出C-index及其95%置信区间
  c_index=sprintf("%.03f", cindex[,"C"])
  c_index.ci_low=sprintf("%.03f", cindex[,"C"]-(se*1.96))
  c_index.ci_high=sprintf("%.03f", cindex[,"C"]+(se*1.96))
  # 拼接C-index及其95%置信区间的字符串
  cindexLabel=paste0(c_index, " (95% CI: ", c_index.ci_low, "-", c_index.ci_high, ")")
  # 在图中添加C-index标签
  text(0.1, 0.85, "C-index:")
  text(0.28, 0.78, cindexLabel)
}

##ROC曲线
# 从合并后的表格中提取因变量，即Type列的数据
y=outTab[,"Type"]

# 使用Simpsons配色方案，生成曲线的颜色
bioCol=pal_simpsons(palette=c("springfield"), alpha=1)(length(2:ncol(outTab)))
aucText=c()  # 初始化保存AUC信息的向量
k=0  # 初始化计数器
# 遍历表格中从第2列开始的每个自变量，计算ROC曲线和AUC
for(x in colnames(outTab)[2:ncol(outTab)]){
  k=k+1
  # 计算ROC曲线，预测值转换为数值类型
  roc1=roc(y, as.numeric(outTab[,x]))     
  if(k==1){
    # 绘制第一条ROC曲线，不添加其他曲线
    plot(roc1, print.auc=F, col=bioCol[k], legacy.axes=T, main="")
    # 保存AUC信息
    aucText=c(aucText, paste0(x,", AUC=",sprintf("%.3f",roc1$auc[1])))
  }else{
    # 绘制后续的ROC曲线，叠加到第一条曲线上
    plot(roc1, print.auc=F, col=bioCol[k], legacy.axes=T, main="", add=TRUE)
    # 保存AUC信息
    aucText=c(aucText, paste0(x,", AUC=",sprintf("%.3f",roc1$auc[1])))
  }
}

# 在图的右下角添加图例，显示每个变量的AUC值
legend("bottomright", aucText, lwd=1, bty="n", col=bioCol, cex=0.9)




# 保存校准图为PDF，并设置横坐标范围
#pdf("30529校准线.pdf")
plot(cali, 
     xlab="Predicted probability", 
     ylab="Actual probability", 
     xlim=c(0,1), ylim=c(0,1),  # 强制坐标范围从0到1
     sub=FALSE)

# 计算并添加C-index文本
cindex <- rcorrcens(Type ~ predict(lrmModel), data = rt)
se <- cindex[, "SD"] / 2
c_index <- sprintf("%.03f", cindex[, "C"])
c_index.ci_low <- sprintf("%.03f", cindex[, "C"] - (se * 1.96))
c_index.ci_high <- sprintf("%.03f", cindex[, "C"] + (se * 1.96))
cindexLabel <- paste0(c_index, " (95% CI: ", c_index.ci_low, "-", c_index.ci_high, ")")
text(0.1, 0.85, "C-index:")
text(0.28, 0.78, cindexLabel)
dev.off()


#pdf("5281校准线.pdf")
plot(cali,
     xlab="Predicted probability",
     ylab="Actual probability", sub=F)
{# 计算C-index并添加标签的代码
  cindex=rcorrcens(Type~predict(lrmModel),data=rt)
  se=cindex[,"SD"]/2
  c_index=sprintf("%.03f", cindex[,"C"])
  c_index.ci_low=sprintf("%.03f", cindex[,"C"]-(se*1.96))
  c_index.ci_high=sprintf("%.03f", cindex[,"C"]+(se*1.96))
  cindexLabel=paste0(c_index, " (95% CI: ", c_index.ci_low, "-", c_index.ci_high, ")")
  text(0.1, 0.85, "C-index:")
  text(0.28, 0.78, cindexLabel)
}
dev.off()

## ROC曲线输出为PDF（横坐标0在左侧）
#pdf("30528ROC.pdf", width=6, height=6)
y=outTab[,"Type"]
bioCol=pal_simpsons(palette=c("springfield"), alpha=1)(length(2:ncol(outTab)))
aucText=c()
k=0
for(x in colnames(outTab)[2:ncol(outTab)]){
  k=k+1
  roc1=roc(y, as.numeric(outTab[,x]))     
  if(k==1){
    plot(roc1, print.auc=F, col=bioCol[k], legacy.axes=T, 
         xlim=c(1,0), # 明确设置x轴范围确保方向正确
         main="") 
    aucText=c(aucText, paste0(x,", AUC=",sprintf("%.3f",roc1$auc[1])))
  }else{
    plot(roc1, print.auc=F, col=bioCol[k], legacy.axes=T, 
         xlim=c(1,0), # 保持与第一条曲线相同的坐标轴设置
         main="", add=TRUE)
    aucText=c(aucText, paste0(x,", AUC=",sprintf("%.3f",roc1$auc[1])))
  }
}
legend("bottomright", aucText, lwd=1, bty="n", col=bioCol, cex=0.9)
dev.off()






library(rms)
library(pROC)
library(ggplot2)
library(ggsci)

# 设置全局绘图参数（字体加粗、字号放大）
pdf.options(family = "sans")  # 设置字体为无衬线（如Arial）
par(lwd = 2, cex = 1.2, font.axis = 2, font.lab = 2, font.main = 2)  # 全局加粗

# 读取数据并构建模型（此处以GSE30528为例）---------------------------
rt <- read.csv("GSE30528诺莫输入.csv", row.names = 1)

# 计算变量分布
ddist <- datadist(rt)
options(datadist = "ddist")

# 构建逻辑回归模型
lrmModel <- lrm(Type ~ TUBB + VCAN, data = rt, x = TRUE, y = TRUE)

# ==================== 诺莫图优化 ====================
# 动态范围计算
lp_values <- predict(lrmModel, type = "lp")
lp_min <- floor(min(lp_values))
lp_max <- ceiling(max(lp_values))
lp_step <- ifelse((lp_max - lp_min) > 5, 2, 1)

# 生成诺莫图
nomo <- nomogram(
  lrmModel,
  lp = TRUE,
  fun = NULL,
  funlabel = "Linear Predictor",
  lp.at = seq(lp_min, lp_max, by = lp_step)
)

# 输出高清PDF（增大画布尺寸）
pdf("诺莫图_优化版30528.pdf", width = 12, height = 8, useDingbats = FALSE)  # 增大尺寸
par(mar = c(5, 8, 3, 3))  # 增加边距防止文字重叠

# 绘制诺莫图（关键参数调整）
plot(nomo,
     cex.axis = 1.5,      # 坐标轴字号
     cex.lab = 1.8,       # 变量名字号
     lmgp = 0.8,          # 刻度线位置
     col.grid = gray(0.9),
     xfrac = 0.3,         # 变量名区域占比
     lwd = 3,             # 线条粗细
     tcl = -0.5           # 刻度线长度
)
dev.off()

# ==================== 校准曲线优化 ====================
# 生成校准曲线
cali <- calibrate(lrmModel, method = "boot", B = 1000)

# 输出高清PDF
#pdf("30529校准线.pdf", width = 8, height = 8)
par(cex.lab = 1.5, cex.axis = 1.3, font = 2)  # 字体参数

plot(cali,
     xlab = "Predicted probability", 
     ylab = "Actual probability", 
     xlim = c(0,1), ylim = c(0,1),
     sub = FALSE,
     lwd = 3  # 加粗线条
)

# 计算并添加C-index（字号放大）
cindex <- rcorrcens(Type ~ predict(lrmModel), data = rt)
se <- cindex[, "SD"] / 2
c_index <- sprintf("%.03f", cindex[, "C"])
c_index.ci <- sprintf("(95%% CI: %.03f-%.03f)", 
                      cindex[, "C"] - (se * 1.96),
                      cindex[, "C"] + (se * 1.96))

text(0.15, 0.85, 
     labels = bquote(bold("C-index: ") * bold(.(c_index))),
     cex = 1.5, adj = 0)
text(0.15, 0.78, 
     labels = c_index.ci,
     cex = 1.3, adj = 0)
dev.off()

# ==================== ROC曲线优化 ====================
# 计算预测概率
nomoRisk <- predict(lrmModel, type = "fitted")
outTab <- cbind(rt, Nomogram = nomoRisk)
outTab <- rbind(id = colnames(outTab), outTab)

# 生成ROC曲线
#pdf("30528ROC.pdf", width = 8, height = 8)
par(cex.lab = 1.5, cex.axis = 1.3, font = 2)

y <- outTab[, "Type"]
bioCol <- pal_simpsons("springfield")(ncol(outTab)-1)
aucText <- c()

for(i in 2:ncol(outTab)){
  roc1 <- roc(y, as.numeric(outTab[,i]))
  
  if(i == 2){
    plot(roc1, 
         col = bioCol[i-1], 
         legacy.axes = TRUE,
         main = "",
         xlab = "1 - Specificity",  # 明确坐标标签
         ylab = "Sensitivity",
         cex.lab = 1.5,
         cex.axis = 1.3,
         lwd = 3)
  } else {
    plot(roc1, 
         col = bioCol[i-1], 
         add = TRUE,
         lwd = 3)
  }
  aucText <- c(aucText, 
               sprintf("%s (AUC = %.3f)", colnames(outTab)[i], roc1$auc))
}

# 添加图例（字号放大）
legend("bottomright", 
       legend = aucText, 
       col = bioCol,
       lwd = 3, 
       bty = "n",
       cex = 1.3,
       text.font = 2)
dev.off()
