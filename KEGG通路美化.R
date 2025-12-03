library(ggkegg)
library(ggh4x)
KEGG <- pathway("hsa04130")
install.packages("ggh4x")

{
KEGG1 <- ggraph(KEGG, layout="manual", x=x, y=y)+
  geom_node_rect(aes(fill1=x, xmin=xmin*2, xmax=xmax*2, ymin=ymin*2, ymax=ymax*2, filter=type=="gene"))+
  geom_node_rect(aes(fill2=y, xmin=xmin*2+width, xmax=xmax*2, ymin=ymin*2, ymax=ymax*2, filter=type=="gene"))+
  scale_fill_multi(aesthetics = c("fill1", "fill2"),
                   name = list("Condition1", "Condition2"),
                   colours = list(
                     scales::brewer_pal(palette = "RdBu")(6),
                     scales::brewer_pal(palette = "RdPu")(6)),
                   guide = guide_colorbar(barheight = unit(50, "pt")))+
  theme_void()
output_overlay_image(KEGG1, high_res=TRUE, use_cache=TRUE, 
                     with_legend_image=TRUE,
                     res=100, legend_space=100,
                     out="KEGG.png")

knitr::include_graphics("KEGG.png")

}




#参考资料：https://noriakis.github.io/software/ggkegg/saving-the-resulting-image.html
