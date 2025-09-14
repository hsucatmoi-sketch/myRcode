install.packages("Seurat")
library(Seurat)
m <- Read10X(data.dir = "/Users/hsutzuyi/Downloads/scdata/")
dim(m)
m[1:5, 1:5]
seu <- CreateSeuratObject(counts = m,project = "scRNA",min.cells = 3,min.features = 200)
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern="^MT-")
nf <- seu$nFeature_RNA
nc <- seu$nCount_RNA
mt <- seu$percent.mt
nf_lo_q   <- as.numeric(quantile(nf, 0.05, na.rm=TRUE))
nf_lo_mad <- median(nf) - 3*mad(nf)
nf_lo     <- max(200, floor(max(nf_lo_q, nf_lo_mad, na.rm=TRUE)))
nf_hi_q   <- as.numeric(quantile(nf, 0.995, na.rm=TRUE))
nf_hi_mad <- median(nf) + 3*mad(nf)
nf_hi     <- ceiling(min(nf_hi_q, nf_hi_mad, na.rm=TRUE))
nc_hi_q   <- as.numeric(quantile(nc, 0.995, na.rm=TRUE))
nc_hi_mad <- median(nc) + 3*mad(nc)
nc_hi     <- ceiling(min(nc_hi_q, nc_hi_mad, na.rm=TRUE))
mt_hi <- 12
cat(sprintf("[建議] nFeature_RNA: >= %d 且 <= %d；nCount_RNA <= %d；percent.mt <= %d%%\n",
            nf_lo, nf_hi, nc_hi, mt_hi))
VlnPlot(seu, features=c("nFeature_RNA","nCount_RNA","percent.mt"), ncol=3, pt.size=0)
seu <- subset(seu, subset =
                nFeature_RNA >= nf_lo &
                nFeature_RNA <= nf_hi &
                nCount_RNA   <= nc_hi &
                percent.mt   <= mt_hi
)
n_before <- ncol(seu) 
n_after  <- ncol(seu)
c(n_before = n_before, n_after = n_after, kept_ratio = n_after/n_before)
FeatureScatter(seu, feature1="nCount_RNA", feature2="nFeature_RNA")
FeatureScatter(seu, feature1="percent.mt", feature2="nCount_RNA")
seu_loose <- subset(seu, subset = 
                      nFeature_RNA >= 500 & percent.mt <= 15
)
c(n_after = ncol(seu), n_loose = ncol(seu_loose))
VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
ElbowPlot(seu)
seu <- JackStraw(seu, num.replicate = 100)
seu <- ScoreJackStraw(seu, dims = 1:20)
JackStrawPlot(seu, dims = 1:20)
markers <- FindAllMarkers(seu, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
head(markers)
x <- FetchData(seu, "MYADM")[,1]
r <- rank(x, ties.method = "average")           
qr <- quantile(r, c(0.25, 0.75))                
grp <- rep("mid", length(r))
grp[r <= qr[1]] <- "MYADM_low"
grp[r >= qr[2]] <- "MYADM_high"
seu$MYADM_group <- factor(grp, levels = c("MYADM_low","mid","MYADM_high"))
table(seu$MYADM_group)
VlnPlot(seu, features = "MYADM", group.by = "MYADM_group", pt.size = 0)
library(fgsea)
DefaultAssay(seu) <- "RNA"
install.packages("fgsea")
library(ggplot2)

ggplot(df_summary, aes(x = group, y = mean, fill = group)) +
  geom_bar(stat = "identity", width = 0.6, color = "black") +
  geom_errorbar(aes(ymin = mean - sem, ymax = mean + sem),
                width = 0.2, size = 0.8) +
  ylab("APC score (mean ± SEM)") +
  theme_minimal() +
  theme(
    legend.position = "none",axis.title.x = element_blank()   # 移除 X 軸標題
  )
pval <- t.test(score ~ group, data = df)$p.value

ggplot(df_summary, aes(x = group, y = mean, fill = group)) +
  geom_bar(stat = "identity", width = 0.6, color = "black") +
  geom_errorbar(aes(ymin = mean - sem, ymax = mean + sem),
                width = 0.2, size = 0.8) +
  ylab("APC score (mean ± SEM)") +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.title.x = element_blank()
  ) +
  annotate("text", x = 1.5, y = max(df_summary$mean + df_summary$sem) + 0.01,
           label = paste0("p = ", signif(pval, 3)))
ncol(seu)                
summary(seu$percent.mt)  
range(seu$nFeature_RNA); range(seu$nCount_RNA)
max(seu$percent.mt)