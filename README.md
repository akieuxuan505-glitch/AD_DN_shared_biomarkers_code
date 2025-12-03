
# 安装并加载GEOquery包
library(GEOquery)

# 指定GEO数据集的ID
gse_id <- "GSE33000"

# 使用getGEO函数获取数据集的基础信息
gse_info <- getGEO(gse_id, destdir = ".", AnnotGPL = F ,getGPL = F) # Failed to download ./GPL96.soft.gz!

# 提取基因表达矩阵
expression_data <- exprs(gse_info[[1]])

# 提取注释信息
#annotation <- featureData(gse_info[[1]])


#查看平台文件列名
#colnames(annotation)

#打印项目文件列表
#dir() 

# 读取芯片平台文件txt
platform_file <- read.delim("GPL571-17391.txt", header = TRUE, sep = "\t", comment.char = "#")

platform_file <- read.delim("GPL4372.annot",stringsAsFactors=FALSE,skip = 27 ) 
##下载的GPL文件的前27行是基本信息，需要跳过，这个基本每个文件都一样，不一样的自己微调
#查看平台文件列名
colnames(platform_file)

# 假设芯片平台文件中有两列，一列是探针ID，一列是基因名
#probe_names <- platform_file$ID
#gene_symbols <- platform_file$Gene.Symbol
platform_file_set=platform_file[,c(1,11)]


#一个探针对应多个基因名，保留第一个基因名
ids = platform_file_set
library(tidyverse)
test_function <- apply(ids,
                       1,
                       function(x){
                         paste(x[1],
                               str_split(x[2],'///',simplify=T),
                               sep = "...")
                       })
x = tibble(unlist(test_function))

colnames(x) <- "ttt" 
#ids <- separate(x,ttt,c("ID","Gene.Symbol"),sep = "\\...")
#dim(ids)
# 查看警告中提到的部分行
#x[c(1830, 1831, 2085, 2110), "ttt"]
ids <- separate(x, ttt, c("ID", "Gene.Symbol"), sep = "\\...", extra = "drop")
#write.csv(ids, file = "ids文件.csv", row.names = TRUE)
#将Matrix格式表达矩阵转换为data.frame格式
expression_data<-read.csv("30122cel文件1.csv",row.names = 1)
exprSet <- data.frame(expression_data)
dim(exprSet)

#给表达矩阵新增加一列ID
exprSet$ID <- rownames(exprSet) # 得到表达矩阵，行名为ID，需要转换，新增一列
#dim(exprSet)
#矩阵表达文件和平台文件有相同列‘ID’，使用merge函数合并
express <- merge(x = exprSet, y = ids, by.x = "ID")

#删除探针ID列
express$ID =NULL

#write.csv(filtered_genes_2, file = "sy3.csv", row.names = TRUE)
#dim(express) 

matrix = express
dim(matrix)
#查看多少个基因重复了
table(duplicated(matrix$Gene.Symbol))


#把重复的Symbol取平均值
matrix <- aggregate(.~Gene.Symbol, matrix, mean)  ##把重复的Symbol取平均值
row.names(matrix) <- matrix$Gene.Symbol  #把行名命名为SYMBOL

dim(matrix)

matrix_na = na.omit(matrix)   #去掉缺失值
dim(matrix_na)

matrix_final = matrix_na[matrix_na$Gene.Symbol != "",]
dim(matrix_final)

matrix_final <- subset(matrix_final, select = -1)  #删除Symbol列（一般是第一列）
dim(matrix_final)

write.csv(matrix_final, file = "30122cel文件处理后1.csv", row.names = TRUE)
write.csv(matrix_final, file = "33000cel文件处理后1.csv", row.names = TRUE)
#+  经过注释、探针名基因名处理、删除基因名为空值、删除缺失值 得到最终 matrix_final
#+==================================================================================
#+========================================================================================


#+==================================================================================
#+========================================================================================
#+增加#(2)离群值处理

#数据离群处理
#处理极端值
#定义向量极端值处理函数
#用于处理异常值，将超出一定范围的值替换为中位数，以减少异常值对后续分析的影响。
dljdz <- function(x, range_factor = 1.5, na.rm = TRUE) {
  # 计算四分位数和四分位距
  Q1 <- quantile(x, 0.25, na.rm = na.rm) # 第一四分位数
  Q3 <- quantile(x, 0.75, na.rm = na.rm) # 第三四分位数
  IQR <- Q3 - Q1                         # 四分位距
  
  # 定义上下界
  lower_bound <- Q1 - range_factor * IQR
  upper_bound <- Q3 + range_factor * IQR
  
  # 中位数替代值
  median_value <- median(x, na.rm = na.rm)
  
  # 替换异常值
  x[x < lower_bound] <- median_value
  x[x > upper_bound] <- median_value
  
  return(x)
}


#第一列设置为行名
matrix_leave=matrix_final

#boxplot(matrix_leave,outline=FALSE, notch=T, las=2)  ##出箱线图
#dev.off()
#dim(matrix_leave)

#处理离群值
matrix_leave_res=apply(matrix_leave,2,dljdz)

#boxplot(matrix_leave_res,outline=FALSE, notch=T, las=2)  ##出箱线图
#dev.off()
dim(matrix_leave_res)

#+增加#(2)离群值处理
#+==================================================================================
#+========================================================================================





#+==================================================================================
#+========================================================================================
#删除 低表达基因

#仅去除在所有样本里表达量都为零的基因（平均值小于1）

# 计算基因表达矩阵的平均值
# gene_avg <- apply(matrix_final, 1, mean)
# # 根据阈值筛选低表达基因
# filtered_genes_1 <- matrix_final[gene_avg >= 1, ] # 表达量平均值小于1的过滤
# dim(filtered_genes_1)


#+================================
#常用过滤标准2(推荐)：
#仅保留在一半以上样本里表达的基因

# 计算基因表达矩阵每个基因的平均值
gene_means <- rowMeans(matrix_final)

# 计算基因平均值的排序百分位数
gene_percentiles <- rank(gene_means) / length(gene_means)

# 获取阈值
#threshold <- 0.25  # 删除后25%的阈值
threshold <- 0.25  # 删除后50%的阈值
# 根据阈值筛选低表达基因
filtered_genes_2 <- matrix_final[gene_percentiles > threshold, ]

# 打印筛选后的基因表达矩阵
dim(filtered_genes_2)

#boxplot(filtered_genes_2,outline=FALSE, notch=T, las=2)  ##出箱线图
#dev.off()
#dim(filtered_genes)
#write.csv(filtered_genes_2, file = "sy3.csv", row.names = TRUE)
#+删除 低表达基因   得到filtered_genes_1 删除平均表达小于1的   得到filtered_genes_2 删除后25%的
#+==================================================================================
#+========================================================================================





#+==================================================================================
#+========================================================================================
### limma的函数归一化，矫正差异  ，表达矩阵自动log2化

#1.归一化不是绝对必要的，但是推荐进行归一化。
#有重复的样本中，应该不具备生物学意义的外部因素会影响单个样品的表达，
#例如中第一批制备的样品会总体上表达高于第二批制备的样品，假设所有样品表达值的范围和分布都应当相似，
#需要进行归一化来确保整个实验中每个样本的表达分布都相似。
#2.归一化要在log2标准化之前做

exprSet = matrix_final
library(limma)
# 
exprSet = normalizeBetweenArrays(exprSet)
# #write.csv(exprSet, file = "表达矩阵12.csv", row.names = TRUE)
exprSet = filtered_genes_2
# # 检查数据是否需要log2转换
class(exprSet)   # 此时数据的格式是矩阵（Matrix）
exprSet <- as.data.frame(exprSet)
class(exprSet)
# 数据预处理函数
process_expression_data <- function(exprSet) {
  # 检查是否为原始计数数据（整数值）
  is_raw_counts <- all(exprSet == floor(exprSet), na.rm = TRUE) && all(exprSet >= 0, na.rm = TRUE)
  
  # 判断是否需要 log2 转换
  if (is_raw_counts) {
    # 替换小于等于 0 的值为极小值以避免 log2 出错
    exprSet[exprSet <= 0] <- 1e-6
    # 进行 log2 转换
    exprSet_clean <- log2(exprSet + 1)  # 加 1 避免 log2(0)
    message("Data appears to be raw counts. Log2 transformation applied.")
  } else {
    # 检查数据是否已归一化或已进行对数转换
    qx <- as.numeric(quantile(exprSet, c(0.25, 0.5, 0.75), na.rm = TRUE))
    if (qx[1] > 0 && qx[1] < 1 && qx[3] > 1 && qx[3] < 2) {
      # 数据分布特征表明可能已进行 log2 转换
      exprSet_clean <- exprSet
      message("Data appears to be already log2-transformed or normalized. No further transformation applied.")
    } else {
      # 默认情况下，不对已归一化的数据重复处理
      exprSet_clean <- exprSet
      message("Data appears normalized (e.g., TPM, FPKM). No transformation applied.")
    }
  }
  
  # 返回处理后的数据
  return(exprSet_clean)
}
#write.csv(exprSet, file = "33000实验1.csv", row.names = TRUE)
# 示例使用
# 假设 exprSet 是输入的表达矩阵
# exprSet <- read.table("your_expression_data.txt", header = TRUE, row.names = 1)
exprSet_clean <- process_expression_data(exprSet)

process_expression_data <- function(exprSet) {
  # 检查是否为原始计数数据（整数值）
  is_raw_counts <- all(exprSet == floor(exprSet), na.rm = TRUE) && all(exprSet >= 0, na.rm = TRUE)
  
  if (is_raw_counts || max(exprSet, na.rm = TRUE) > 100) {
    # 强制对大范围数据进行 log2 转换
    exprSet[exprSet <= 0] <- 1e-6  # 替换小于等于0的值
    exprSet_clean <- log2(exprSet + 1)  # log2 转换
    message("Data appears to be raw counts or has a large range. Log2 transformation applied.")
  } else {
    # 数据已归一化，无需处理
    exprSet_clean <- exprSet
    message("Data appears normalized (e.g., TPM, FPKM). No transformation applied.")
  }
  
  return(exprSet_clean)
}

exprSet_clean <- process_expression_data(exprSet)
boxplot(exprSet_clean, las = 2, col = "lightblue", main = "Boxplot of exprSet_clean")
dev.off()
write.csv(exprSet_clean, file = "122063全做.csv", row.names = TRUE)
# boxplot(exprSet_clean, outline = FALSE, notch = T, las = 2)
# dev.off()
#保存最终数据
#save(exprSet_clean, file = "exprSet_clean_75percent_filter.RData")
#write.csv(exprSet_clean, file = "sy1.1.csv", row.names = TRUE)
#write.csv(exprSet, file = "33000实验1.csv", row.names = TRUE)
# 安装并加载GEOquery包
library(GEOquery)

# 指定GEO数据集的ID
gse_id <- "GSE30122"

# 使用getGEO函数获取数据集的基础信息
gse_info <- getGEO(gse_id, destdir = ".", AnnotGPL = FALSE ,getGPL = F)


#提取临床信息 方法一：$或者@ ，配合str()观察结构
pdata = gse_info$GSE30122_series_matrix.txt.gz@phenoData@data
pdata = gse_info$GSE28146_series_matrix.txt.gz@phenoData@data

#构建样本分组信息
group_data = pdata[,c('geo_accession','characteristics_ch2.3')]
group_data = pdata[,c('geo_accession','title')]

table(group_data$title)
# 使用grepl函数判断字符串是否包含'abc'，并进行相应的修改
#group_data$group_easy <- ifelse(grepl("indiv", group_data$title), "indiv", "AD")
# 假设 group_data 是已有的数据框
# 查看 group_data 的前几行，确保 characteristics_ch2.3 存在
head(group_data$title)

# 创建一个新列，根据 characteristics_ch2.3 的内容进行分组
group_data$group <- ifelse(grepl("VaD", group_data$title, ignore.case = TRUE), "VaD",
                           ifelse(grepl("AD", group_data$title, ignore.case = TRUE), "AD",
                                  ifelse(grepl("Control", group_data$title, ignore.case = TRUE), "Control", 
                                         "Unknown")))  # 处理未匹配的情况，标记为 "Unknown"

# 查看结果
head(group_data)
write.csv(group_data, file = "group30122.csv", row.names = TRUE)


group1 = group_data[,c('geo_accession','group_easy')]
table(group1$group_easy)

write.csv(group3, file = "group3.csv", row.names = TRUE)








