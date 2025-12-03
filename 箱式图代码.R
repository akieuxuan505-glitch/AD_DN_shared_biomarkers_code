
library(pcutils)
library(ggstatsplot)
library(PMCMRplus) 
library(ggplot2) 
library(cowplot) 

set.seed(123)

#包含基因名和分组这两列
data <- read.table("表达矩阵.txt",sep = "\t",check.names = F,stringsAsFactors = F,header = T)

{
# 请根据您的实际数据结构进行调整
plist = list()
for (i in 1:9) {
  plist[[i]] = group_box(tab = data[c("ACSF2")], group = "group", metadata = data, 
                         mode = i,p_value1 = "t.test") +#t.test，wilcox.test，anova，kruskal.test等方法进行比较
    ggtitle(paste0("mode", i)) +
    theme_classic() + 
    theme(legend.position = "none")
}

# 绘制箱式图
plot_grid(plotlist = plist, ncol = 3)
}


# 单独展示第某一个模型
plot(plist[[4]])

# 安装依赖包



library(pcutils)
library(ggstatsplot)
library(PMCMRplus)
library(ggplot2)
library(cowplot)

set.seed(123)

# 读取 CSV 文件（替换原 TXT 文件）
data <- read.csv("CXCR4箱图.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
data <- read.csv("TUBB箱线图.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
data <- read.csv("VCAN箱线图.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
data <- read.csv("IMPDH2箱线图.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)

#data <- read.csv("30529CXCR4箱线图.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
data <- read.csv("30529TUBB箱线图.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
data <- read.csv("30529VCAN箱线图.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
#data <- read.csv("30529IMPDH2箱线图.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)


data <- read.csv("GSE28146CXCR4验证.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
data <- read.csv("GSE28146TUBB验证.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
data <- read.csv("GSE28146VCAN验证.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
data <- read.csv("GSE28146IMPDH2验证.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)

data <- read.csv("GSE48350CXCR4验证.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
data <- read.csv("GSE48350TUBB验证.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
data <- read.csv("GSE48350VCAN验证.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
data <- read.csv("GSE48350IMPDH2验证.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)


data <- read.csv("30528TUBB.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
data <- read.csv("30528VCAN.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)

data <- read.csv("30122TUBB箱线.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
data <- read.csv("30122VCAN箱线.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)




# {
#   # 请根据您的实际数据结构进行调整
#   plist = list()
#   for (i in 1:9) {
#     plist[[i]] = group_box(tab = data[c("TUBB")], group = "group", metadata = data, 
#                            mode = i, p_value1 = "t.test") +  # t.test，wilcox.test，anova，kruskal.test等方法进行比较
#       ggtitle(paste0("mode", i)) +
#       theme_classic() + 
#       theme(legend.position = "none")
#   }
#   
#   # 绘制箱式图
#   plot_grid(plotlist = plist, ncol = 3)
# }
# 
# # 单独展示某一个模型（这里是模式 4）
# plot(plist[[2]])
# 
# dev.off()




# 修改每个箱线图的主题设置
plist = list()
for (i in 1:9) {
  plist[[i]] = group_box(tab = data[c("TUBB")], group = "group", metadata = data, 
                         mode = i, p_value1 = "t.test") +
    ggtitle(paste0("mode", i)) +
    theme_classic() + 
    theme(
      legend.position = "none",
      # 全局文本加粗加大
      text = element_text(face = "bold", size = 12),          # 基础字体
      axis.title = element_text(face = "bold", size = 14),    # 坐标轴标题
      axis.text = element_text(face = "bold", size = 10),     # 坐标轴刻度文字
      plot.title = element_text(face = "bold", size = 16, hjust = 0.5) # 标题居中
    )
}

# 保存高分辨率图片（推荐PNG格式）
library(cowplot)
combined_plot <- plot_grid(plotlist = plist, ncol = 3)
# ggsave("combined_plot.png", combined_plot, 
#        width = 15, height = 10, dpi = 600, units = "in")

# 单独输出模式4的高清图
ggsave("30122TUBB.png", plist[[2]], 
       width = 6, height = 6, dpi = 600)
