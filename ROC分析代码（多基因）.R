# 加载pROC包，用于绘制ROC曲线
library(pROC)    

# 设置工作路径，文件读写都将在这个路径下进行
 
# 读入CSV文件，第一列作为行名
rt=read.csv("输入文件（多基因）.csv",row.names = 1)  
# 选择目标变量y，通常是样本的分类标签
y=colnames(rt)[1]

# 定义绘图时使用的颜色，
#如果列数超过4，则使用彩虹颜色
bioCol=c("red","blue","green","yellow")
if(ncol(rt)>4){
	bioCol=rainbow(ncol(rt))}

#绘制
pdf("ROC(多基因).pdf",width=5,height=5)

# 绘制第一个基因的ROC曲线
roc1=roc(rt[,y], as.vector(rt[,2]))
aucText=c( paste0(colnames(rt)[2],", AUC=",sprintf("%0.3f",auc(roc1))) )
plot(roc1, col=bioCol[1])

# 绘制其他基因的ROC曲线，循环处理剩余基因
for(i in 3:ncol(rt)){
	roc1=roc(rt[,y], as.vector(rt[,i]))
	lines(roc1, col=bioCol[i-1])
	aucText=c(aucText, paste0(colnames(rt)[i],", AUC=",sprintf("%0.3f",auc(roc1))) )
}

# 添加图例，显示各基因的AUC值
legend("bottomright", aucText,lwd=2,bty="n",col=bioCol[1:(ncol(rt)-1)])
# 关闭PDF，完成绘图
dev.off()


