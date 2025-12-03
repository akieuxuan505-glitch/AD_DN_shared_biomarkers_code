library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)

# ------------------------------
# 读入基因数据
# ------------------------------
genes_df <- read.csv("GOKEGG.csv")

# ------------------------------
# 基因符号转 ENTREZID
# ------------------------------
entrezIDs <- bitr(genes_df$gene,
                  fromType = "SYMBOL",
                  toType = c("ENTREZID", "SYMBOL"),
                  OrgDb = org.Hs.eg.db)
gene <- entrezIDs$ENTREZID

# ------------------------------
# GO 富集分析
# ------------------------------
go <- enrichGO(gene          = gene,
               OrgDb         = org.Hs.eg.db,
               pvalueCutoff  = 0.05,
               qvalueCutoff  = 0.05,
               ont           = "all",
               readable      = TRUE)

# ------------------------------
# 拆分结果
# ------------------------------
go_result <- go@result
go_bp_df <- go_result[go_result$ONTOLOGY == "BP", ]
go_cc_df <- go_result[go_result$ONTOLOGY == "CC", ]
go_mf_df <- go_result[go_result$ONTOLOGY == "MF", ]

# ------------------------------
# 创建子对象
# ------------------------------
create_sub_enrich <- function(df, ontology) {
  new("enrichResult",
      result         = df,
      pvalueCutoff   = go@pvalueCutoff,
      pAdjustMethod  = go@pAdjustMethod,
      qvalueCutoff   = go@qvalueCutoff,
      organism       = go@organism,
      ontology       = ontology,
      gene           = go@gene,
      universe       = go@universe,
      geneSets       = go@geneSets,
      readable       = go@readable)
}

go_bp <- create_sub_enrich(go_bp_df, "BP")
go_cc <- create_sub_enrich(go_cc_df, "CC")
go_mf <- create_sub_enrich(go_mf_df, "MF")

# ------------------------------
# 自定义绘图主题（统一加粗文字）
# ------------------------------
bold_theme <- function() {
  theme(
    text = element_text(face = "bold", size = 12),       # 全部文本加粗
    axis.title = element_text(face = "bold", size = 14), # 坐标轴标题
    axis.text = element_text(face = "bold", size = 12),  # 坐标轴刻度
    legend.title = element_text(face = "bold"),          # 图例标题
    legend.text = element_text(face = "bold"),           # 图例文字
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5) # 主标题
  )
}

# ------------------------------
# 绘制并保存图表
# ------------------------------
plot_and_save <- function(obj, filename, title) {
  pdf(filename, width = 10, height = 7)  # 适当增加画布尺寸
  print(
    dotplot(obj, 
            showCategory = 10,
            label_format = 50,  # 调整标签换行长度
            title = title) +
      bold_theme() +           # 应用自定义主题
      scale_color_gradient(low = "red", high = "blue")  # 增强颜色对比
  )
  dev.off()
}

# 生成所有图表
plot_and_save(go_bp, "GO_BP_dotplot.pdf", "GO Biological Process (BP)")
plot_and_save(go_cc, "GO_CC_dotplot.pdf", "GO Cellular Component (CC)")
plot_and_save(go_mf, "GO_MF_dotplot.pdf", "GO Molecular Function (MF)")




# ------------------------------
# KEGG 富集分析
# ------------------------------
kk <- enrichKEGG(gene          = gene,
                 keyType       = "kegg",
                 organism      = "hsa",
                 pvalueCutoff  = 0.1,
                 qvalueCutoff  = 0.1,
                 pAdjustMethod = "fdr")

# # 保存分析结果（添加列名并优化格式）
# #write.table(as.data.frame(kk), 
#             file = "KEGG_results.txt", 
#             sep = "\t", 
#             quote = FALSE, 
#             row.names = FALSE,
#             col.names = TRUE)


# 修改后的KEGG绘图函数（与GO保持完全一致的样式）
plot_and_save_kegg <- function(obj, filename, title) {
  pdf(filename, width = 10, height = 7)
  
  print(
    dotplot(obj, 
            showCategory = 10,
            label_format = 50,
            title = title) +
      theme_bw() +  # 添加与GO一致的白色背景和边框[1,8](@ref)
      bold_theme() + 
      scale_color_gradient(
        low = "red",
        high = "blue",
        name = "Adjusted p-value"
      ) +
      scale_size_continuous(
        range = c(3, 8),
        name = "Gene Count"
      ) +
      # 添加网格线设置（与GO完全一致）
      theme(
        panel.grid.major = element_line(color = "grey90", linewidth = 0.2),  # 主网格线
        panel.grid.minor = element_line(color = "grey95", linewidth = 0.1),  # 次网格线
        panel.border = element_rect(color = "black", linewidth = 0.5)  # 边框加粗
      )
  )
  dev.off()
}

# 生成KEGG气泡图
plot_and_save_kegg(kk, 
                   "KEGG_dotplot.pdf", 
                   "KEGG Pathway Enrichment")

