# Fgfr1_analysis

To be written












sessionInfo()
R version 4.3.3 (2024-02-29 ucrt)
Platform: x86_64-w64-mingw32/x64 (64-bit)
Running under: Windows 10 x64 (build 19045)

Matrix products: default


locale:
[1] LC_COLLATE=English_Sweden.utf8  LC_CTYPE=English_Sweden.utf8    LC_MONETARY=English_Sweden.utf8
[4] LC_NUMERIC=C                    LC_TIME=English_Sweden.utf8    

time zone: Europe/Stockholm
tzcode source: internal

attached base packages:
[1] stats4    stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
 [1] distinct_1.14.5             readxl_1.4.5                writexl_1.5.4               hdWGCNA_0.4.06             
 [5] GeneOverlap_1.38.0          UCell_2.6.2                 tidygraph_1.3.1             ggraph_2.2.2               
 [9] igraph_2.2.1                ggrepel_0.9.6               harmony_1.2.4               Rcpp_1.1.1                 
[13] WGCNA_1.74                  fastcluster_1.3.0           dynamicTreeCut_1.63-1       patchwork_1.3.2            
[17] cowplot_1.2.0               lubridate_1.9.4             forcats_1.0.1               stringr_1.6.0              
[21] purrr_1.2.1                 readr_2.1.6                 tidyr_1.3.2                 tibble_3.3.1               
[25] tidyverse_2.0.0             dplyr_1.2.0                 plyr_1.8.9                  scater_1.30.1              
[29] ggplot2_3.5.2               scuttle_1.12.0              qs_0.27.3                   celda_1.18.2               
[33] Matrix_1.6-5                scDblFinder_1.16.0          SingleCellExperiment_1.24.0 SummarizedExperiment_1.32.0
[37] Biobase_2.62.0              GenomicRanges_1.54.1        GenomeInfoDb_1.38.8         IRanges_2.36.0             
[41] S4Vectors_0.40.2            BiocGenerics_0.48.1         MatrixGenerics_1.14.0       matrixStats_1.5.0          
[45] BiocParallel_1.36.0         SeuratDisk_0.0.0.9021       Seurat_5.4.0                SeuratObject_5.3.0         
[49] sp_2.2-0                   

loaded via a namespace (and not attached):
  [1] spatstat.sparse_3.1-0     bitops_1.0-9              httr_1.4.7                RColorBrewer_1.1-3       
  [5] doParallel_1.0.17         doRNG_1.8.6.2             backports_1.5.0           tools_4.3.3              
  [9] sctransform_0.4.3         R6_2.6.1                  lazyeval_0.2.2            uwot_0.2.4               
 [13] withr_3.0.2               gridExtra_2.3             preprocessCore_1.64.0     progressr_0.18.0         
 [17] cli_3.6.5                 spatstat.explore_3.7-0    fastDummies_1.7.5         enrichR_3.4              
 [21] spatstat.data_3.1-9       proxy_0.4-29              ggridges_0.5.7            pbapply_1.7-4            
 [25] Rsamtools_2.18.0          foreign_0.8-86            parallelly_1.46.1         WriteXLS_6.8.0           
 [29] limma_3.58.1              impute_1.76.0             rstudioapi_0.18.0         generics_0.1.4           
 [33] RApiSerialize_0.1.4       BiocIO_1.12.0             combinat_0.0-8            gtools_3.9.5             
 [37] ica_1.0-3                 spatstat.random_3.4-4     ggbeeswarm_0.7.3          abind_1.4-8              
 [41] lifecycle_1.0.5           yaml_2.3.12               edgeR_4.0.16              gplots_3.3.0             
 [45] SparseArray_1.2.4         Rtsne_0.17                grid_4.3.3                promises_1.5.0           
 [49] dqrng_0.4.1               crayon_1.5.3              miniUI_0.1.2              lattice_0.22-5           
 [53] beachmat_2.18.1           knitr_1.51                pillar_1.11.1             metapod_1.10.1           
 [57] rjson_0.2.23              xgboost_3.1.3.1           future.apply_1.20.1       codetools_0.2-19         
 [61] glue_1.8.0                spatstat.univar_3.1-6     data.table_1.18.2.1       vctrs_0.7.1              
 [65] png_0.1-8                 spam_2.11-3               cellranger_1.1.0          gtable_0.3.6             
 [69] cachem_1.1.0              xfun_0.56                 S4Arrays_1.2.1            mime_0.13                
 [73] RcppEigen_0.3.4.0.2       survival_3.5-8            iterators_1.0.14          statmod_1.5.1            
 [77] bluster_1.12.0            fitdistrplus_1.2-6        ROCR_1.0-12               nlme_3.1-164             
 [81] bit64_4.6.0-1             RcppAnnoy_0.0.23          irlba_2.3.7               rpart_4.1.23             
 [85] vipor_0.4.7               KernSmooth_2.23-22        otel_0.2.0                colorspace_2.1-2         
 [89] Hmisc_5.2-5               nnet_7.3-19               tidyselect_1.2.1          bit_4.6.0                
 [93] compiler_4.3.3            curl_7.0.0                htmlTable_2.4.3           BiocNeighbors_1.20.2     
 [97] hdf5r_1.3.12              DelayedArray_0.28.0       plotly_4.12.0             stringfish_0.18.0        
[101] rtracklayer_1.62.0        caTools_1.18.3            checkmate_2.3.4           scales_1.4.0             
[105] lmtest_0.9-40             digest_0.6.39             goftest_1.2-3             spatstat.utils_3.2-1     
[109] rmarkdown_2.30            XVector_0.42.0            base64enc_0.1-6           htmltools_0.5.9          
[113] pkgconfig_2.0.3           sparseMatrixStats_1.14.0  fastmap_1.2.0             rlang_1.1.7              
[117] htmlwidgets_1.6.4         shiny_1.12.1              DelayedMatrixStats_1.24.0 farver_2.1.2             
[121] zoo_1.8-15                jsonlite_2.0.0            BiocSingular_1.18.0       RCurl_1.98-1.17          
[125] magrittr_2.0.4            Formula_1.2-5             GenomeInfoDbData_1.2.11   dotCall64_1.2            
[129] viridis_0.6.5             reticulate_1.44.1         stringi_1.8.7             MCMCprecision_0.4.2      
[133] zlibbioc_1.48.2           MASS_7.3-60.0.1           parallel_4.3.3            listenv_0.10.0           
[137] deldir_2.0-4              graphlayouts_1.2.2        Biostrings_2.70.3         splines_4.3.3            
[141] tensor_1.5.1              hms_1.1.4                 locfit_1.5-9.12           spatstat.geom_3.7-0      
[145] rngtools_1.5.2            RcppHNSW_0.6.0            reshape2_1.4.5            ScaledMatrix_1.10.0      
[149] XML_3.99-0.20             evaluate_1.0.5            tester_0.3.0              RcppParallel_5.1.11-1    
[153] scran_1.30.2              tweenr_2.0.3              tzdb_0.5.0                foreach_1.5.2            
[157] httpuv_1.6.16             RANN_2.6.2                polyclip_1.10-7           future_1.69.0            
[161] scattermore_1.2           ggforce_0.5.0             rsvd_1.0.5                xtable_1.8-4             
[165] restfulr_0.0.16           RSpectra_0.16-2           later_1.4.5               viridisLite_0.4.3        
[169] memoise_2.0.1             beeswarm_0.4.0            GenomicAlignments_1.38.2  cluster_2.1.6            
[173] timechange_0.4.0          globals_0.19.0           
