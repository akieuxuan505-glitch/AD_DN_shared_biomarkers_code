# # 加载pROC包，用于绘制ROC曲线
# library(pROC)   
# 
# #设置工作路径
#  
# 
# # 读入CSV文件，第一列作为行名
# rt=read.csv("5281TUBB.csv",row.names = 1)
# 
# # 选择目标变量y，通常是样本的分类标签
# y=colnames(rt)[1]
# # 将其改为你感兴趣的基因
# x="TUBB" 
# 
# # 绘制ROC曲线，使用目标变量y和基因x的表达值
# ROC=roc(rt[,y], as.vector(rt[,x]))
# 
# pdf("ROC(单基因).pdf",width=5,height=5)
# 
# # 绘制ROC曲线，并显示AUC值，曲线颜色为红色
# plot(ROC, print.auc=TRUE, col="red")
# # 关闭，完成绘图
# dev.off()



# 加载 pROC 包
library(pROC)

# 读取数据
rt <- read.csv("30529VCAN.csv", row.names = 1)
rt <- read.csv("28146VCAN单基因.csv", row.names = 1)
rt <- read.csv("28146TUBB单基因.csv", row.names = 1)
rt <- read.csv("48350VCAN单基因.csv", row.names = 1)
rt <- read.csv("48350TUBB单基因.csv", row.names = 1)
rt <- read.csv("30528VCAN单基因.csv", row.names = 1)
rt <- read.csv("30528TUBB单基因.csv", row.names = 1)
rt <- read.csv("GSE1297TUBB单基因.csv", row.names = 1)
rt <- read.csv("GSE1297VCAN单基因.csv", row.names = 1)

rt <- read.csv("荧光值测试.csv", row.names = 1)


# 目标变量（分类标签）
y <- colnames(rt)[1]

# 感兴趣的基因
x <- "VCAN"
x <- "yuce"
# 计算 ROC 曲线
ROC <- roc(rt[, y], as.vector(rt[, x]))

# 计算 AUC 置信区间
ci_result <- ci.auc(ROC)

# 创建 PDF 文件保存图形
pdf("111.pdf", width = 5, height = 5)

# 绘制 ROC 曲线，显示 AUC 值
plot(ROC, print.auc = FALSE, col = "red", main = paste("ROC Curve for", x))

# 添加图例，显示基因名、AUC值和置信区间
legend("bottomright", 
       legend = c(
         paste("Gene: ", x),
         paste("AUC: ", round(ROC$auc, 3)),
         paste("95% CI: ", round(ci_result[1], 3), "-", round(ci_result[3], 3))
       ),
       col = "red",
       lwd = 2,
       bty = "n"  # 去掉图例边框
)

# 关闭图形设备
dev.off()

# 设置全局图形参数：Times New Roman字体 + 加粗
par(  # 设置英文字体
    font = 2,                    # 全局字体加粗
    lwd = 2,                     # 全局线条加粗
    bty = "l")                   # 加粗坐标轴边框

# 绘制ROC曲线（确保所有元素加粗）
plot(ROC, 
     print.auc = FALSE, 
     col = "red", 
     lwd = 3,  # 进一步加粗曲线
     cex.lab = 1.6)   # 加粗坐标轴标签

# 添加图例（确保所有元素加粗）
legend("bottomright", 
       legend = c(
         paste("AUC: ", round(ROC$auc, 3)),
         paste("95% CI: ", round(ci_result[1], 3), "-", round(ci_result[3], 3))
       ),
       col = "red",
       lwd = 3,          # 加粗图例线条
       bty = "n",        # 去掉图例边框
       text.font = 2,    # 加粗图例文字
       cex = 1.1,        # 增大文字尺寸
       seg.len = 1.5)    # 加长图例线条


# 设置输出为PDF格式，使用Times New Roman字体
pdf("ROC_Curve.pdf", width = 6, height = 6, family = "Times")

# 设置全局图形参数：加粗所有元素
par(font = 4,  # 全局字体加粗
    lwd = 3,   # 全局线条加粗
    bty = "l") # 加粗坐标轴边框

# 绘制ROC曲线（横坐标从1.0到0.0）
plot(ROC, 
     print.auc = FALSE, 
     col = "red", 
     lwd = 3,        # 加粗曲线
     cex.lab = 2.0,  # 加粗坐标轴标签
     xlim = c(1, 0), # 设置横坐标从1.0到0.0
     xlab = "Specificity",  # 更新横坐标标签
     ylab = "Sensitivity")     # 确保纵坐标标签存在

# 添加图例（确保所有元素加粗）
legend("bottomright", 
       legend = c(
         paste("AUC: ", round(ROC$auc, 3)),
         paste("95% CI: ", round(ci_result[1], 3), "-", round(ci_result[3], 3))
       ),
       col = "red",
       lwd = 3,          # 加粗图例线条
       bty = "n",        # 去掉图例边框
       text.font = 2.2,    # 加粗图例文字
       cex = 1.9,        # 增大文字尺寸
       seg.len = 1.5)    # 加长图例线条

# 关闭PDF设备，保存文件
dev.off()
# # 加载 pROC 包
# library(pROC)
# 
# # 读取数据
# rt <- read.csv("30529TUBB.csv", row.names = 1)
# 
# # 目标变量（分类标签）
# y <- colnames(rt)[1]
# 
# # 感兴趣的基因
# x <- "TUBB"
# 
# # 计算 ROC 曲线
# ROC <- roc(rt[, y], as.vector(rt[, x]))
# 
# # 计算 AUC 置信区间
# ci_result <- ci.auc(ROC)
# 
# # 创建 PDF 文件保存图形
# pdf("ROC(单基因).pdf", width = 5, height = 5)
# 
# # 绘制 ROC 曲线，显示 AUC 值
# plot(ROC, print.auc = FALSE, col = "red", main = paste("ROC Curve for", x))
# 
# # 添加图例，显示基因名、AUC值和置信区间
# legend("bottomright", 
#        legend = c(
#          paste("Gene: ", x),
#          paste("AUC: ", round(ROC$auc, 3)),
#          paste("95% CI: ", round(ci_result[1], 3), "-", round(ci_result[3], 3))
#        ),
#        col = "red",
#        lwd = 2,
#        bty = "n"  # 去掉图例边框
# )
# 
# # 关闭图形设备
# dev.off()
