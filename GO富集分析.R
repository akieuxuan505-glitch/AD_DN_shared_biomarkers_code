# 加载所需的R包
library(clusterProfiler)  # 用于进行GO富集分析和其他功能注释分析
library(ggplot2)  # 用于创建数据可视化图形
library(dplyr)  # 提供数据操作和处理功能，如过滤、排序等
library(org.Hs.eg.db)  # 提供人类基因组注释数据库，用于基因ID转换和注释
library(viridis)  # 提供色彩映射方案，用于创建视觉效果更佳的图形

# 设置工作目录
 # 设置当前工作目录为指定路径，便于后续文件的读写操作

# 读取基因
genes <- read.csv("GOKEGG输入基因.csv")  # 读取包含核心基因的CSV文件，并将其存储在变量genes中

# 将基因符号转换为ENTREZ ID
ID <- bitr(genes$gene, fromType = "SYMBOL", 
           toType = c("ENTREZID", "SYMBOL"),
           OrgDb = org.Hs.eg.db)  # 使用bitr函数将基因符号(SYMBOL)转换为ENTREZ ID，OrgDb参数指定使用的人类基因组注释数据库

# GO富集分析
GO <- enrichGO(gene = ID$ENTREZID,  # 输入的基因列表为ENTREZ ID
               OrgDb = org.Hs.eg.db,  # 指定使用的人类基因组注释数据库
               keyType = "ENTREZID",  # 基因ID的类型为ENTREZ ID
               ont = "ALL",  # 进行所有GO分类（包括BP, CC, MF）的富集分析
               pAdjustMethod = "BH",  # 使用Benjamini-Hochberg方法调整p值，控制多重检验的假阳性率
               pvalueCutoff = 0.05,  # 设置p值的过滤阈值为0.01，只保留显著富集的GO条目
               qvalueCutoff = 0.05,  # 设置q值的过滤阈值为0.05，用于进一步过滤显著富集的GO条目
               readable = T)  # 将ENTREZ ID转换为可读的基因符号

# 将GO富集分析的结果转换为数据框
GO1 <- as.data.frame(GO)  

##写出分析结果
write.csv(GO1,"GO富集分析结果.csv")

# 选择p值最小的前5个条目
top5 <- GO1 %>%
  group_by(ONTOLOGY) %>%  # 按照GO条目的本体类型（如BP, MF）进行分组
  arrange(pvalue) %>%  # 对每个组中的条目按p值进行升序排列，p值越小代表富集越显著
  slice_head(n = 5)  # 从每个组中选择前5个p值最小的条目

# 选择BP和MF分类中的条目
df_top5 <- rbind(subset(top5, ONTOLOGY=="CC"), 
                 subset(top5, ONTOLOGY=="MF"))  

# 设置因子水平顺序
df_top5$ONTOLOGY <- factor(df_top5$ONTOLOGY, levels=c('CC', 'MF'))  # 将ONTOLOGY列转换为因子，并设定因子水平的顺序
df_top5$Description <- factor(df_top5$Description, levels = rev(df_top5$Description))  # 将Description列转换为因子，并按条目描述的顺序反转

# 设置绘图尺寸
options(repr.plot.width=7, repr.plot.height=6.5)  # 设置绘图的宽度为7，高度为6.5，单位为英寸

# 定义颜色和颜色映射方案
color <- c('lightsteelblue', 'mistyrose3')  # 自定义两个颜色，用于绘图中不同ONTOLOGY分类的填充颜色
cmap <- c("viridis", "magma", "inferno", "plasma", "cividis", "rocket", "mako", "turbo")  # 定义一组颜色映射方案的列表，用于后续选择

# 创建条形图
p <- ggplot(data = df_top5, aes(x = Count, y = Description, fill=ONTOLOGY)) +
  geom_bar(width = 0.5, stat = 'identity') +  # 创建条形图，x轴为Count，y轴为Description，使用自定义颜色
  theme_classic() +  # 使用简洁的主题样式
  scale_x_continuous(expand = c(0,0.5)) +  # 调整x轴的扩展范围
  scale_fill_manual(values = alpha(color, 0.66))  # 手动设置填充颜色的透明度为0.66

# 添加GO条目的标签
p <- p + theme(axis.text.y = element_blank()) +  # 隐藏y轴的文本标签
  geom_text(data = df_top5,
            aes(x = 0.1, y = Description, label = Description),  # 在每个条形图旁边添加描述文本标签
            size = 4.8,  # 设置文本标签的大小
            hjust = 0)  # 使标签左对齐

# 不想显示条目下基因就不运行这些代码

p <- p + geom_text(data = df_top5,
                   aes(x = 0.1, y = Description, label = geneID, color=-log10(pvalue)),  # 在描述标签下方添加基因ID和p值的文本标签
                   size = 4,  # 设置文本大小
                   fontface = 'italic',  # 使文本为斜体
                   hjust = 0,  # 使标签左对齐
                   vjust = 2.7) +  # 设置垂直方向的偏移量
  scale_colour_viridis(option=cmap[5], direction=1)  # 使用选定的颜色映射方案，并反转颜色方向

# 添加图形标题和调整文本样式
p <- p + labs(title = 'Enriched top 5 CC and MF(GO)') +  # 为图形添加标题
  theme(
    plot.title = element_text(size = 14, face = 'bold'),  # 设置标题的字体大小和加粗效果
    axis.title = element_text(size = 13),  # 设置轴标题的字体大小
    axis.text = element_text(size = 11),  # 设置轴标签的字体大小
    axis.ticks.y = element_blank())  

# 显示最终绘图
p  
# 保存绘图为PDF文件
ggsave("GO富集分析(什么也不显示).pdf", p, w=7, h=6.5)  # 将图形保存为PDF格式的文件，指定宽度和高度为7x6.5英寸
