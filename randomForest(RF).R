
#引用包
library(randomForest)

library(limma)
library(ggpubr)
set.seed(4321)

## 从指定路径读取基因表达矩阵文件，并将第一列设为行名
data <-read.csv("GSE5281RF处理数据.csv",row.names = 1)
#data <-read.csv("GSE30529SRF处理数据.csv",row.names = 1)
#读入你的目的基因
genelist<-read.csv("group5281.csv",row.names = 1)
#genelist<-read.csv("group30529RF.csv",row.names = 1)
#将分类信息中的`type`列转换为字符型向量，作为样本的分组标签
group <- as.character(genelist$type)


#随机森林树
# 使用随机森林算法构建模型，响应变量为`group`，自变量为`data`中的所有基因表达数据
#ntree=500指定构建500棵树
rf=randomForest(as.factor(group)~., data=data, ntree=500)
#?randomForest
# pdf(file="随机森林图.pdf", width=6, height=6)
# plot(rf, main="Random forest", lwd=2)
# dev.off()
#pdf(file="随机森林图.pdf", width=8, height=6)  # 增大画布尺寸
par(cex=1.2, font.lab=2, font.main=2, font.axis=2)  # font=2表示加粗，cex=1.2放大字体
plot(rf, main="Random forest", lwd=3,
     cex.main=1.5,    # 标题放大1.5倍
     cex.lab=1.3,     # 坐标标签放大
     cex.axis=1.1)    # 坐标刻度放大
dev.off()

#在随机森林模型中，找出分类误差率最低的树数目
#`which.min`返回误差最小的那一行对应的树数量
optionTrees=which.min(rf$err.rate[,1])
# 输出误差最小的树数目，用于后续优化模型
optionTrees
# 重新构建随机森林模型，使用刚才确定的最佳树数目`optionTrees`
rf2=randomForest(as.factor(group)~., data=data, ntree=optionTrees)
plot(rf2, main="Random forest", lwd=2)

# 绘制基因的重要性图
importance=importance(x=rf2)
# 从优化后的随机森林模型中提取各基因的重要性指标
importance=as.data.frame(importance)
# 将重要性指标转换为数据框格式，以便后续操作
importance$size=rownames(importance)
# 将行名（基因名）作为新列添加到数据框中
importance=importance[,c(2,1)]

names(importance)=c("Gene","importance")

#展示前20个基因的重要性
# 按照重要性指标从高到低对基因进行排序
af=importance[order(importance$importance,decreasing = T),]
af=af[1:15,]
##绘制柱状图
p1=ggplot(af, aes(x=reorder(Gene, importance), y=importance, fill=importance)) +  
  geom_bar(stat="identity", width=0.7) +  
  coord_flip() +  
  scale_fill_gradient(low=ggsci::pal_npg()(2)[1], high=ggsci::pal_npg()(2)[2]) +  
  labs(x="Gene", y="Importance", title="Top 15 Genes by Importance") +  
  theme_bw() +  
  theme(axis.text.x=element_text(angle=0, hjust=1), 
        axis.text.y=element_text(size=12),
        plot.title=element_text(hjust=0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())  
p1
#保存图片
pdf(file="重要性基因1.pdf", width=6, height=6)
print(p1)
dev.off()

p2=ggdotchart(af, x = "Gene", y = "importance",
             color = "importance", 
             sorting = "descending",                       
             add = "segments",                             
             add.params = list(color = "lightgray", size = 2), 
             dot.size = 6,                        
             font.label = list(color = "white", size = 9,
                               vjust = 0.5),               
             ggtheme = theme_bw()         ,               
             rotate=TRUE                                       )
p3=p2+ geom_hline(yintercept = 0, linetype = 2, color = "lightgray")+
  gradient_color(palette =c(ggsci::pal_npg()(2)[2],ggsci::pal_npg()(2)[1])      ) 
  
#保存图片
p3
pdf(file="重要性基因2.pdf", width=6, height=6)
print(p3)
dev.off()

#挑选疾病特征基因
# 按照基因的重要性从高到低排序
rfGenes=importance[order(importance[,"importance"], decreasing = TRUE),]
write.csv(rfGenes,"基因特征.csv")



# 柱状图调整
p1 <- ggplot(af, aes(x=reorder(Gene, importance), y=importance, fill=importance)) +  
  geom_bar(stat="identity", width=0.7) +  
  coord_flip() +  
  scale_fill_gradient(low=ggsci::pal_npg()(2)[1], high=ggsci::pal_npg()(2)[2],
                      guide = guide_colorbar(title.position = "top", 
                                             title.theme = element_text(size=14, face="bold"))) + 
  labs(x="Gene", y="Importance", title="Top 15 Genes by Importance") +  
  theme_bw() +  
  theme(
    text = element_text(size=14, face="bold"),  # 全局字体设置
    axis.text.x = element_text(angle=0, hjust=1, color="black", size=12),
    axis.text.y = element_text(color="black", size=12),
    axis.title = element_text(size=14, face="bold"),
    plot.title = element_text(hjust=0.5, size=16, face="bold"),
    legend.title = element_text(size=12),
    legend.text = element_text(size=10),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

# 点图调整
p3 <- ggdotchart(af, x = "Gene", y = "importance",
                 color = "importance", 
                 sorting = "descending",                       
                 add = "segments",                             
                 add.params = list(color = "lightgray", size = 2), 
                 dot.size = 8,  # 增大点尺寸
                 font.label = list(color = "white", size=11, face="bold", vjust=0.5),
                 ggtheme = theme_bw()) +
  geom_hline(yintercept = 0, linetype=2, color="lightgray") +
  gradient_color(palette = c(ggsci::pal_npg()(2)[2],ggsci::pal_npg()(2)[1])) +
  theme(
    axis.text.y = element_text(size=12, face="bold", color="black"),
    axis.text.x = element_text(size=12, face="bold", color="black"),
    axis.title = element_text(size=14, face="bold"),
    plot.title = element_text(size=16, face="bold", hjust=0.5),
    legend.title = element_text(size=12, face="bold"),
    legend.text = element_text(size=10)
  )
