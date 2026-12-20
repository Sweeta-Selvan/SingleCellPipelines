library("Seurat")
library("SeuratDisk")
file_path = file.choose()
#convert h5ad file to h5seurat
Convert(file_path, dest = "h5seurat")
#Load the h5seurat file
h5_path = "C:\\Users\\Rajan Quvae\\Downloads\\688185ad-11c2-4172-a53a-f4f1f4076860.h5seurat"
seu_obj = LoadH5Seurat(h5_path)

#explore dataset
seu_obj
#dimension
dim(seu_obj)
# check metadata
head(seu_obj@meta.data)
Reductions(seu_obj)
Assays(seu_obj)
#create seurat object
'''seurat.object = CreateSeuratObject(counts = seu_obj, project = "Rpipeline", min.cells = 3, min.features = 200)
class(seurat.object)
View(seurat.object@metadata)'
#quality control
VlnPlot(seu_obj, features = c("nCount_RNA", "nFeature_RNA", "percent.mt"), ncol = 3)
library(ggplot2)
FeatureScatter(seu_obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") + geom_smooth(method = 'lm') 
#filtering
seu_obj = subset(seu_obj, subset = "nFeature_RNA" > 200 & "nFeature_RNA" < 6000 & "percent.mt"< 10)
#Normalize 
seu_obj = NormalizeData(seu_obj)
#Find variable features
seu_obj = FindVariableFeatures(seu_obj)
#to see top10 variable genes
top10 = head(VariableFeatures(seu_obj),10)
top10
#Plot the variable genes
plot1 = VariableFeaturePlot(seu_obj)
LabelPoints(plot = plot1, points = top10)
#scale data
#all.genes = rownames(seu_obj)
seu_obj = ScaleData(seu_obj, features = VariableFeatures(seu_obj))
#Dimensional reduction (PCA)
seu_obj = RunPCA(seu_obj, features = VariableFeatures(object= seu_obj))
#look at 5 principal components
print(seu_obj[["pca"]], dims= 1:5, nfeatures = 5)
#visualize pca plot
ElbowPlot(seu_obj)
#clustering
#Find neighbor graph
seu_obj = FindNeighbors(seu_obj, dims = 1:15)
seu_obj = FindClusters(seu_obj, resolution = c(0.1, 0.3, 0.5, 0.7, 1))
View(seu_obj@meta.data)
#visuaize clusters
DimPlot(seu_obj, group.by = "RNA_snn_res.0.1", label = TRUE)
#Idents of clusters
Idents(seu_obj)
Idents(seu_obj) = "RNA_snn_res.0.1"
Idents(seu_obj)
#UMAP
seu_obj = RunUMAP(seu_obj, dims = 1:15)
#Visualize umap
DimPlot(seu_obj, reduction = "umap")
#Find markers for every cluster compared to every other cluster
seu_obj.markers = FindAllMarkers(seu_obj, logfc.threshold = 0.25, min.pct = 0.1, only.pos = TRUE)
library(dplyr)
seu_obj.markers %>% group_by(cluster) %>% dplyr :: filter(avg_log2FC > 1)
#find markers for cluster 0
cluster0.markers = FindMarkers(seu_obj, ident.1 = 0, logfc.threshold = 0.25, test.use = 'roc', only.pos = TRUE)
cluster0.markers
#extract top markers
top = seu_obj.markers %>% group_by(cluster) %>% dplyr :: filter(avg_log2FC > 1) %>% slice_max(avg_log2FC, n = 1)
top
top %>% select(cluster, gene, avg_log2FC)
#visualize marker genes
FeaturePlot(seu_obj, "FBLN7", label = TRUE)
FeaturePlot(seu_obj, "ENSG00000276241", label = TRUE)
#visualize for all clusters
FeaturePlot(seu_obj, features = c("FBLN7","ENSG00000276241","CD300H","ENSG00000250850", "ZMAT4","TRBV12-3",
"REG4", "ENSG00000229855", "CHI3L1","ENSG00000228033","ENSG00000248991"),label = TRUE)
#extract top3 markers
top3 = seu_obj.markers %>% group_by(cluster) %>% dplyr :: filter(avg_log2FC > 1) %>% slice_max(avg_log2FC, n = 3)
top3
top3 %>% select(cluster, gene, avg_log2FC)
print(top3, n = Inf)
#Heatmap
DoHeatmap(seu_obj, features = top3$gene) + NoLegend()
#plot the known marker genes
FeaturePlot(seu_obj,features = c("CD3D", "CD3E", "CD4", "CD8A",
               "MS4A1", "CD79A", "CD14", "LYZ",
               "NKG7", "GNLY"))
DotPlot(seu_obj,features = c("CD3D", "CD3E", "CD4", "CD8A",
               "MS4A1", "CD79A", "CD14", "LYZ",
               "NKG7", "GNLY")) + RotatedAxis()



