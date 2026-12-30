#' Plot cell-type expression profiles with GO and KEGG enrichment
#'
#' Identifies differential genes in a Seurat object, selects top genes per cell
#' type, and combines expression profiles with GO biological process and KEGG
#' enrichment annotations using ClusterGVis.
#'
#' @param seurat A Seurat object with expression data suitable for Seurat
#'   differential expression analysis and gene identifiers compatible with the
#'   selected organism annotation database. Uses the active assay and the
#'   metadata columns specified below.
#' @param celltype Name of a factor metadata column containing cell-type
#'   annotations. Remove unused levels and missing values before calling.
#'   Defaults to "Celltype".
#' @param group_by Name of a factor metadata column defining comparisons. If
#'   different from celltype, exactly two observed levels are required, with
#'   both groups represented in each cell type; the second level is compared
#'   against the first. If identical to celltype, calls
#'   Seurat::FindAllMarkers(). Defaults to "group".
#' @param deg_pname Differential expression P-value column to filter and rank:
#'   "p.value" uses p_val and "p.adj" uses p_val_adj. Defaults to "p.value".
#' @param deg_pvalue Strict upper bound for the selected differential
#'   expression P value. Defaults to 0.05.
#' @param logfc_threshold Passed to logfc.threshold in Seurat::FindMarkers() or
#'   Seurat::FindAllMarkers(). Defaults to 0.5.
#' @param min_pct Passed to min.pct in the Seurat marker test. Defaults to 0.1.
#' @param test_use Differential expression test passed to test.use in the
#'   Seurat marker test. Defaults to "wilcox". Results must contain avg_log2FC
#'   for downstream ranking.
#' @param only_pos Logical passed to only.pos in the Seurat marker test.
#'   Defaults to FALSE, retaining both directions. In two-group comparisons,
#'   positive fold changes indicate higher expression in the second group
#'   level.
#' @param species Numeric taxonomy identifier: 9606 for human or 10090 for
#'   mouse. No other species are supported. Defaults to 9606.
#' @param genes_topn_enrich Positive integer giving the maximum number of
#'   differential genes per cluster used for both expression profiles and
#'   enrichment. Defaults to 50. NULL is not supported by the current
#'   implementation because the selected-gene table would remain undefined.
#' @param genes_topn_show Positive integer giving the maximum number of
#'   labelled genes per cluster, selected from the genes_topn_enrich subset.
#'   Defaults to 20. Increasing this value cannot add genes outside that
#'   subset.
#' @param pathway_topn Maximum number of enrichment terms per group passed as
#'   topn to enrichCluster() for plot annotations. Defaults to 10. Does not
#'   limit the returned full enrichment tables.
#' @param enrich_pname Enrichment filtering option, "p.value" (default) or
#'   "p.adj". Plot annotations always use raw P values. With "p.adj", a warning
#'   is issued and the returned full enrichment tables are additionally
#'   filtered by p.adjust < enrich_pvalue.
#' @param enrich_pvalue Enrichment cutoff passed as pvalueCutoff to
#'   enrichCluster(). Also used as the strict adjusted P-value cutoff for
#'   returned full tables when enrich_pname = "p.adj". Defaults to 0.05.
#'
#' @details
#' Both metadata columns must be factors whose levels exactly match their
#' observed values. Their level order determines cell-type ordering and the
#' direction of two-group comparisons. When group_by equals celltype, marker
#' testing uses FindAllMarkers() before the function resets active identities;
#' set Idents(seurat) to the intended cell-type factor before calling for
#' compatibility with the installed Seurat version.
#'
#' Genes passing the differential expression cutoff are ranked within each
#' cluster by increasing selected P value, breaking ties by decreasing absolute
#' avg_log2FC. Up to genes_topn_enrich genes per cluster are passed to
#' prepareDataFromscRNA() with showAverage = TRUE, after setting active
#' identities to celltype. Thus expression profiles use the selected subset,
#' not every significant gene. Labels are selected from the same subset, and
#' duplicate labels are removed. An error is raised if no genes pass the
#' differential expression thresholds.
#'
#' GO biological process (type = "BP") and KEGG enrichment are run separately
#' with seed = 5201314. Plot annotations use topn = pathway_topn. Additional
#' enrichment calls with topn = NULL produce the full tables returned after the
#' enrichment cutoff. With enrich_pname = "p.adj", these full tables receive an
#' additional adjusted P-value filter, whereas plot annotations retain raw
#' P-value filtering; the displayed terms may therefore differ from the
#' returned tables.
#'
#' The combined plot uses plot.type = "both", left-side gene labels and
#' expression profiles, GO and KEGG annotation blocks, and enrichment bars.
#' Colours are obtained from basicR::get_colors(). The function does not
#' explicitly save figures or result tables; plot contains the value returned
#' by visCluster(), which may also draw on the current graphics device.
#'
#' The implementation attaches dplyr, Seurat, ClusterGVis, scRNAtoolVis,
#' org.Hs.eg.db, org.Mm.eg.db, and ggplot2, and also uses basicR. Both organism
#' annotation packages must be installed regardless of species. Every call
#' sources ~/scripts/Function/01_Bio_Data_and_Plot_Function.R; this external
#' script must exist and its dependencies must be available. It is not supplied
#' by bioscR.
#'
#' @return A list with plot (the return value of visCluster()) and result, a
#'   nested list containing DEGs_all (all genes passing the differential
#'   expression cutoff), DEGs_enrich (the selected genes used for expression
#'   profiles and enrichment), TopGenes (the subset used for labels), enrichBP
#'   (the full GO biological process enrichment table), and enrichKEGG (the
#'   full KEGG enrichment table). Enrichment tables may be NULL when no result
#'   is available. Full enrichment tables are not restricted by pathway_topn.
#'   The function does not return a modified Seurat object.
#'
#' @examples
#' \dontrun{
#' library(Seurat)
#' # Requires ~/scripts/Function/01_Bio_Data_and_Plot_Function.R
#' # and the packages listed in Details.
#' seu <- readRDS("seurat.rds")
#' seu$Celltype <- droplevels(factor(seu$Celltype))
#' # Replace control and treatment with the two observed group names.
#' seu$group <- factor(seu$group, levels = c("control", "treatment"))
#' res <- visCluster_plot(
#'   seurat = seu, celltype = "Celltype", group_by = "group",
#'   deg_pname = "p.adj", species = 9606,
#'   genes_topn_enrich = 50, genes_topn_show = 10
#' )
#' res$plot
#' res$result$DEGs_all
#' res$result$enrichBP
#' res$result$enrichKEGG
#'
#' # Find cell-type markers instead of comparing two groups within cell types.
#' Idents(seu) <- seu$Celltype
#' markers <- visCluster_plot(
#'   seurat = seu, celltype = "Celltype", group_by = "Celltype",
#'   only_pos = TRUE
#' )
#' }
#' @export
visCluster_plot <- function(seurat,
                            celltype = "Celltype",
                            group_by = "group",
                            deg_pname = "p.value",
                            deg_pvalue = 0.05,
                            logfc_threshold = 0.5,
                            min_pct = 0.1,
                            test_use = "wilcox",
                            only_pos = FALSE,
                            species = 9606,
                            genes_topn_enrich = NULL,
                            genes_topn_show = 20,
                            pathway_topn = 10,
                            enrich_pname = "p.value",
                            enrich_pvalue = 0.05,
                            genes_topn_heatmap = 50,
                            entich_type = c("BP","CC","MF","KEGG"),
                            specific_genes = NULL,
                            group_colors = NULL
                           ){

    suppressPackageStartupMessages({
        library(dplyr)
        library(Seurat)
        library(ClusterGVis)
        library(scRNAtoolVis)
        library(ggplot2)
    })

    red <- "\033[31m"
    reset <- "\033[0m"

    ########################################
    # 参数检查
    ########################################
    if(!deg_pname %in% c("p.value", "p.adj")){
        stop("deg_pname must be 'p.value' or 'p.adj'")
    }

    if(!enrich_pname %in% c("p.value", "p.adj")){
        stop("enrich_pname must be 'p.value' or 'p.adj'")
    }

    # 选择需要保留和展示的富集类型
    if(!is.character(entich_type) || length(entich_type) == 0L ||
       anyNA(entich_type) || !all(entich_type %in% c("BP","CC","MF","KEGG"))){
        stop("entich_type must contain BP, CC, MF or KEGG.")
    }

    entich_type <- unique(entich_type)

    if(!is.null(specific_genes) &&
       (!is.character(specific_genes) || anyNA(specific_genes) || any(!nzchar(specific_genes)))){
        stop("specific_genes must contain non-empty gene names or be NULL.")
    }

    if(!requireNamespace("bioBulkR", quietly = TRUE)){
        stop("Package bioBulkR is required.")
    }

    if(deg_pname == "p.value"){ degpname <- "p_val"}
    if(deg_pname == "p.adj"){ degpname <- "p_val_adj"}

    # Top N 参数：NULL 表示不限制基因或通路数量
    for (arg in c("genes_topn_enrich", "genes_topn_heatmap", "genes_topn_show", "pathway_topn")){
        value <- get(arg)
        if(!is.null(value) && (!is.numeric(value) || length(value) != 1L ||  !is.finite(value) || value < 1 || value != floor(value))){
            stop(paste0(arg, " must be a positive integer or NULL."))
        }
    }

    if(!all(c(celltype, group_by) %in% colnames(seurat@meta.data))){
        stop("celltype or group_by not found in metadata.")
    }

    if(!is.numeric(deg_pvalue) || length(deg_pvalue) != 1L ||
       !is.finite(deg_pvalue) || deg_pvalue <= 0 || deg_pvalue > 1 ||
       !is.numeric(enrich_pvalue) || length(enrich_pvalue) != 1L ||
       !is.finite(enrich_pvalue) || enrich_pvalue <= 0 || enrich_pvalue > 1){
        stop("P-value thresholds must be in (0, 1].")
    }

    ########################################
    # 检查 celltype factor
    ########################################

    celltype_levels <- levels(seurat@meta.data[[celltype]])
    celltype_unique <- unique(as.character(seurat@meta.data[[celltype]]))

    if(!setequal(celltype_levels, celltype_unique)){
        cat("\n",red,"Celltype factor levels do not match unique values. Please check factor setting.",reset,"\n")
        flush.console()
        stop(".........")
    }

    ########################################
    # 检查 group factor
    ########################################
    group_levels <- levels(seurat@meta.data[[group_by]])
    group_unique <- unique(as.character(seurat@meta.data[[group_by]]))

    if(!setequal(group_levels, group_unique)){
        cat("\n",red,"group factor levels do not match unique values. Please check factor setting.",reset,"\n")
        flush.console()
        stop(".........")
    }

    # 单个细胞类型的组间比较按 group_by 计算热图各列的平均表达
    heatmap_by <- celltype
    heatmap_levels <- celltype_levels
    if(length(celltype_levels) == 1L && group_by != celltype){
        heatmap_by <- group_by
        heatmap_levels <- group_levels
    }

    if(!is.null(group_colors)){
        if(!is.character(group_colors) || length(group_colors) < length(heatmap_levels)){
            stop("group_colors must contain at least ", length(heatmap_levels),
                 " colors for the heatmap groups.", call. = FALSE)
        }

        group_colors <- group_colors[seq_along(heatmap_levels)]
        if(anyNA(group_colors) || any(!nzchar(group_colors))){
            stop("group_colors contains a missing or empty color.", call. = FALSE)
        }
        tryCatch(grDevices::col2rgb(group_colors),
                 error = function(e) stop("group_colors contains an invalid R color.", call. = FALSE))
        group_colors <- setNames(group_colors, heatmap_levels)
    }

    ########################################
    # FindMarkers / FindAllMarkers
    ########################################
    if(group_by == celltype){
        seurat_markers_all <- Seurat::FindAllMarkers(seurat,
                                                     group.by = group_by,
                                                     logfc.threshold = logfc_threshold,
                                                     min.pct = min_pct,
                                                     test.use = test_use,
                                                     only.pos = only_pos
                                                    )

        seurat_markers_all <- seurat_markers_all %>% dplyr::filter(.data[[degpname]] < deg_pvalue)
        
    }else{
        if(length(group_levels) != 2){
            cat("\n",red,"groups number is not 2 !",reset,"\n")
            flush.console()
            stop(".........")
        }


        seurat_markers_list <- lapply(celltype_levels,
                function(ctype){
                    subseurat <- seurat[,seurat@meta.data[[celltype]] == ctype]
                    subseurat@meta.data[[celltype]] <- droplevels(subseurat@meta.data[[celltype]])

                    if("sample" %in% colnames(subseurat@meta.data)){
                        if(is.factor(subseurat@meta.data$sample)){
                            subseurat@meta.data$sample <- droplevels(subseurat@meta.data$sample)
                        }
                    }

                    if(is.factor(subseurat@meta.data[[group_by]])){
                        subseurat@meta.data[[group_by]] <- droplevels(subseurat@meta.data[[group_by]])
                    }

                    if(!all(group_levels %in% as.character(subseurat@meta.data[[group_by]]))){
                        stop(paste0("Both groups are required in cell type: ", ctype))
                    }

                    result <- Seurat::FindMarkers(subseurat,
                                                  group.by = group_by,
                                                  ident.1 = group_levels[2],
                                                  ident.2 = group_levels[1],
                                                  logfc.threshold = logfc_threshold,
                                                  min.pct = min_pct,
                                                  test.use = test_use,
                                                  only.pos = only_pos
                                                 )

                    result$cluster <- ctype
                    result$gene <- rownames(result)

                    result <- result %>%  dplyr::filter(.data[[degpname]] < deg_pvalue)
                    return(result)
                }
            )


        seurat_markers_all <- dplyr::bind_rows( seurat_markers_list)
    }

    ########################################
    # 检查 DEG / 排序
    ########################################
    if(nrow(seurat_markers_all) == 0){
        stop("No DEGs passed the specified thresholds.")
    }

    # 优先按指定 P 值升序；P 值相同则按 |log2FC| 降序
    seurat_markers_all <- seurat_markers_all %>%
        dplyr::mutate(cluster = factor(as.character(cluster),levels = celltype_levels),gene = as.character(gene)) %>%
        dplyr::filter(!is.na(cluster), !is.na(gene), nzchar(gene)) %>% dplyr::group_by(cluster) %>%
        dplyr::arrange(.data[[degpname]], dplyr::desc(abs(avg_log2FC)),gene, .by_group = TRUE) %>%
        dplyr::distinct(cluster, gene, .keep_all = TRUE) %>% dplyr::ungroup()

    if(nrow(seurat_markers_all) == 0){
        stop("No valid DEGs after filtering.")
    }

    # 组间比较时，正 log2FC 对应 ident.1，负 log2FC 对应 ident.2
    group_comparison <- group_by != celltype
    block_info <- data.frame(celltype = celltype_levels, enrichment_group = celltype_levels)
    if(group_comparison){
        block_info <- data.frame(celltype = rep(celltype_levels, each = length(group_levels)),
                                 enrichment_group = rep(group_levels, times = length(celltype_levels)))
        seurat_markers_all <- seurat_markers_all %>%
            dplyr::filter(is.finite(avg_log2FC), avg_log2FC != 0) %>%
            dplyr::mutate(direction = ifelse(avg_log2FC > 0, "up", "down"),
                          enrichment_group = ifelse(avg_log2FC > 0, group_levels[2], group_levels[1]),
                          block_key = (as.integer(cluster) - 1L) * length(group_levels) +
                                      match(enrichment_group, group_levels))
    }else{
        seurat_markers_all$block_key <- as.integer(seurat_markers_all$cluster)
    }

    ########################################
    # 富集分析基因
    #
    # NULL: 所有满足 DEG 阈值的基因
    # Top N: 每个富集区块分别选取
    ########################################
    seurat_markers_enrich <- seurat_markers_all

    if(!is.null(genes_topn_enrich)){
        seurat_markers_enrich <- seurat_markers_enrich %>% dplyr::group_by(block_key) %>%
            dplyr::slice_head(n = genes_topn_enrich) %>% dplyr::ungroup()
    }

    ########################################
    # 热图基因
    #
    # 与富集分析基因分别选取
    # 保留原版 prepareDataFromscRNA 的全局基因去重方式
    # 同一基因若命中多个群，按 celltype factor 顺序保留首次
    ########################################
    seurat_markers_heatmap <- seurat_markers_all

    if(!"RNA" %in% names(seurat@assays)){
        stop("RNA assay is required for the original heatmap workflow.")
    }

    seurat_markers_heatmap <- seurat_markers_heatmap %>%
        dplyr::filter(gene %in% rownames(seurat[["RNA"]]))

    if(!is.null(genes_topn_heatmap)){
        # 指定的 DEG 即使超出热图 Top N，也保留对应的表达行
        specific_heatmap <- seurat_markers_heatmap %>%
            dplyr::filter(gene %in% specific_genes)
        seurat_markers_heatmap <- seurat_markers_heatmap %>% dplyr::group_by(block_key) %>%
            dplyr::slice_head(n = genes_topn_heatmap) %>% dplyr::ungroup()
        seurat_markers_heatmap <- dplyr::bind_rows(seurat_markers_heatmap, specific_heatmap) %>%
            dplyr::arrange(block_key)
    }

    # 保证 C1/C2/... 与实际热图 block 一致，避免去重后出现空 block
    seurat_markers_heatmap <- seurat_markers_heatmap %>% dplyr::distinct(gene, .keep_all = TRUE)

    if(nrow(seurat_markers_heatmap) == 0){
        stop("No DEGs available for the heatmap in RNA assay.")
    }

    heatmap_genes <- seurat_markers_heatmap
    extra_genes <- intersect(setdiff(specific_genes, heatmap_genes$gene), rownames(seurat[["RNA"]]))

    if(length(extra_genes) > 0){
        # 指定的非 DEG 仅加入热图，放入平均表达最高的区块
        extra_expr <- SeuratObject::LayerData(seurat, assay = "RNA", layer = "data", features = extra_genes)

        if(nrow(extra_expr) > 0){
            extra_types <- seurat@meta.data[colnames(extra_expr), celltype]
            extra_groups <- seurat@meta.data[colnames(extra_expr), group_by]
            available_blocks <- if(group_comparison) unique(seurat_markers_heatmap$block_key) else seq_len(nrow(block_info))
            extra_means <- vapply(available_blocks,
                                  function(i){
                                      keep <- extra_types == block_info$celltype[i] &
                                              extra_groups == block_info$enrichment_group[i]
                                      Matrix::rowMeans(extra_expr[, keep, drop = FALSE])
                                  },
                                  numeric(nrow(extra_expr))
                                 )
            extra_blocks <- available_blocks[max.col(matrix(extra_means, ncol = length(available_blocks)), ties.method = "first")]
            heatmap_genes <- dplyr::bind_rows(heatmap_genes,
                                             data.frame(gene = rownames(extra_expr),
                                                        cluster = factor(block_info$celltype[extra_blocks], levels = celltype_levels),
                                                        block_key = extra_blocks)
                                            ) %>% dplyr::arrange(block_key)
        }
    }

    enrich_blocks <- unique(seurat_markers_enrich$block_key)
    missing_blocks <- setdiff(enrich_blocks, heatmap_genes$block_key)

    if(length(missing_blocks) > 0){
        warning("Some enrichment blocks have no heatmap rows after filtering/deduplication; ",
                "their enrichment results are still returned: ",
                paste(block_info$celltype[missing_blocks], block_info$enrichment_group[missing_blocks], collapse = ", "))
    }

    ########################################
    # species
    ########################################
    if(!species %in% c(9606, 10090)){
        stop("species only supports 9606 (human) or 10090 (mouse).")
    }

    ########################################
    # prepareData
    #
    # 将绘图所需基因传入 prepareDataFromscRNA
    ########################################
    Idents(seurat) <- seurat@meta.data[[heatmap_by]]
    st_data <- prepareDataFromscRNA(object = seurat,
                                    diffData = heatmap_genes %>% dplyr::transmute(gene, cluster = block_key),
                                    showAverage = TRUE,
                                    scaleData = FALSE
                                   )

    if(is.null(st_data$wide.res) || nrow(st_data$wide.res) == 0){
        stop("prepareDataFromscRNA returned no heatmap genes.")
    }

    # 各细胞类型平均表达相同的基因使用 Z-score 0，避免零方差导致 NaN
    heatmap_columns <- setdiff(colnames(st_data$wide.res), c("gene", "cluster"))
    heatmap_matrix <- as.matrix(st_data$wide.res[, heatmap_columns, drop = FALSE])
    invalid_rows <- rowSums(!is.finite(heatmap_matrix)) > 0
    if(any(invalid_rows)){
        stop("Non-finite RNA average expression in heatmap genes: ",
             paste(st_data$wide.res$gene[invalid_rows], collapse = ", "), call. = FALSE)
    }

    heatmap_palette <- list(col_range = c(-2, 0, 2), col_color = c("#08519C", "white", "#A50F15"))
    heatmap_legend <- list(title = "Z-score")
    if(heatmap_by != celltype){
        # 两组共用平均表达色标，保留同组内不同基因的表达高低
        heatmap_matrix <- log2(heatmap_matrix + 1)
        expression_range <- range(heatmap_matrix)
        midpoint <- stats::median(heatmap_matrix)
        if(expression_range[1] == expression_range[2]){
            expression_range <- midpoint + c(-0.1, 0.1)
        }else if(midpoint %in% expression_range){
            midpoint <- mean(expression_range)
        }
        heatmap_palette$col_range <- c(expression_range[1], midpoint, expression_range[2])
        heatmap_legend$title <- "Expression"
    }else{
        heatmap_sd <- apply(heatmap_matrix, 1, stats::sd)
        constant_rows <- is.na(heatmap_sd) | heatmap_sd == 0
        if(any(constant_rows)){
            heatmap_sd[constant_rows] <- 1
            message("Constant RNA average expression, displayed with Z-score 0: ",
                    paste(st_data$wide.res$gene[constant_rows], collapse = ", "))
        }
        heatmap_matrix <- t(scale(t(heatmap_matrix), scale = heatmap_sd))
    }
    st_data$wide.res[, heatmap_columns] <- as.data.frame(heatmap_matrix)
    heatmap_rows <- match(st_data$long.res$gene, st_data$wide.res$gene)
    heatmap_cols <- match(st_data$long.res$cell_type, heatmap_columns)
    st_data$long.res$norm_value <- heatmap_matrix[cbind(heatmap_rows, heatmap_cols)]

    # 根据 ClusterGVis 实际输出的 gene/cluster 关系核对 C1/C2/... mapping
    cluster_check <- st_data$wide.res %>%
        dplyr::transmute(gene = as.character(gene),block = as.character(cluster)) %>%
        dplyr::left_join(heatmap_genes %>% dplyr::select(gene, block_key),by = "gene") %>%
        dplyr::distinct(block, block_key)

    if(anyNA(cluster_check$block_key) || anyDuplicated(cluster_check$block) || anyDuplicated(cluster_check$block_key)){
        stop("Invalid ClusterGVis cluster mapping. Check prepareDataFromscRNA version.")
    }

    cluster_check$block_id <- suppressWarnings(as.integer(cluster_check$block))

    if(anyNA(cluster_check$block_id) ||
       !identical(sort(cluster_check$block_id), seq_len(nrow(cluster_check)))){
        stop("ClusterGVis cluster IDs are not consecutive integers.")
    }

    cluster_map <- cluster_check %>% dplyr::arrange(block_id) %>%
        dplyr::transmute(group = paste0("C", block_id),block_key,in_heatmap = TRUE)

    missing_levels <- setdiff(enrich_blocks, cluster_map$block_key)

    if(length(missing_levels) > 0){
        cluster_map <- dplyr::bind_rows(cluster_map,
                                        data.frame(group = paste0("C", nrow(cluster_map) + seq_along(missing_levels)),
                                                   block_key = missing_levels,in_heatmap = FALSE
                                                  )
        )
    }
    cluster_map$celltype <- block_info$celltype[cluster_map$block_key]
    cluster_map$enrichment_group <- block_info$enrichment_group[cluster_map$block_key]
    block_info$cluster <- if(length(celltype_levels) > 1L){
        paste(block_info$celltype, block_info$enrichment_group, sep = " / ")
    }else{
        block_info$enrichment_group
    }

    ########################################
    # Top genes
    # 每个热图区块独立选取 Top N，仅对实际参与表达热图的基因进行标注
    # 不参与 enrichment
    ########################################
    actual_genes <- as.character(st_data$wide.res$gene)
    seurat_markers_heatmap <- seurat_markers_heatmap %>%
        dplyr::filter(gene %in% actual_genes)

    seurat_markers_top <- seurat_markers_heatmap

    if(!is.null(genes_topn_show)){
        seurat_markers_top <- seurat_markers_top %>% dplyr::group_by(block_key) %>%
            dplyr::slice_head(n = genes_topn_show) %>% dplyr::ungroup()
    }

    missing_specific <- setdiff(specific_genes, actual_genes)
    if(length(missing_specific) > 0){
        warning("Specific genes unavailable in the RNA heatmap: ",
                paste(missing_specific, collapse = ", "), call. = FALSE)
    }

    specific_top <- heatmap_genes %>%
        dplyr::filter(gene %in% specific_genes, gene %in% actual_genes,
                      !gene %in% seurat_markers_top$gene)
    seurat_markers_top <- dplyr::bind_rows(seurat_markers_top, specific_top)
    markGenes <- unique(seurat_markers_top$gene)

    ########################################
    # enrichment
    #
    # 直接调用 bioBulkR::enrich_go_kegg()
    # 每个区块独立富集，组间比较时分开分析上调和下调基因
    # 不生成 bioBulkR 自己的富集图
    ########################################
    enrichpname <- if(enrich_pname == "p.adj") "p.adjust" else "pvalue"

    enrich_list <- lapply(seq_len(nrow(cluster_map)),
        function(i){
            ctype <- cluster_map$celltype[i]
            comparison_group <- cluster_map$enrichment_group[i]
            genes <- unique(seurat_markers_enrich$gene[seurat_markers_enrich$block_key == cluster_map$block_key[i]])
            genes <- genes[!is.na(genes) & nzchar(genes)]

            if(length(genes) == 0){
                return(NULL)
            }

            # 使用 bioBulkR 原有富集分析流程
            # filter_pvalue = 1 用于保留富集结果（不提前按 0.05 截断）
            # 合并后统一按富集类型和 P 值筛选
            enrich_result <- tryCatch(
                bioBulkR::enrich_go_kegg(genes = genes,
                                         species = species,
                                         p_name = enrich_pname,
                                         filter_pvalue = 1,
                                         pvalueCutoff = 1,
                                         qvalueCutoff = 1,
                                         plot_type = NULL
                                        ),
                error = function(e){
                    stop(paste0("bioBulkR::enrich_go_kegg failed for ", ctype, " / ", comparison_group,
                                " | ", conditionMessage(e)),call. = FALSE)
                }
            )

            res <- enrich_result$result

            if(is.null(res) || nrow(res) == 0){
                return(NULL)
            }

            if(!all(c("ONTOLOGY", "ID", "Description", "GeneRatio",
                      "pvalue", "p.adjust") %in% colnames(res))){
                stop("Unexpected result format from bioBulkR::enrich_go_kegg().")
            }

            res <- res %>% dplyr::mutate(ONTOLOGY = as.character(ONTOLOGY),
                                         Description = as.character(Description),
                                         group = cluster_map$group[i],
                                         celltype = ctype,
                                         enrichment_group = comparison_group,
                                         direction = if(group_comparison){
                                             if(comparison_group == group_levels[2]) "up" else "down"
                                         }else NA_character_
                                        )
            return(res)
        }
    )

    enrich_all <- dplyr::bind_rows(enrich_list)

    # 无富集结果时仍保持统一的返回格式
    if(nrow(enrich_all) == 0){
        enrich_all <- data.frame(ONTOLOGY = character(),
                                     ID = character(),
                                     Description = character(),
                                     GeneRatio_raw = character(),
                                     GeneRatio = numeric(),
                                     BgRatio = character(),
                                     RichFactor = numeric(),
                                     FoldEnrichment = numeric(),
                                     zScore = numeric(),
                                     pvalue = numeric(),
                                     p.adjust = numeric(),
                                     qvalue = numeric(),
                                     geneID = character(),
                                     Count = integer(),
                                     group = character(),
                                     celltype = character(),
                                     enrichment_group = character(),
                                     direction = character()
                                    )
    }

    enrich_all <- enrich_all %>%
        dplyr::filter(ONTOLOGY %in% entich_type,
                      !is.na(.data[[enrichpname]]),
                      .data[[enrichpname]] < enrich_pvalue)

    ########################################
    # Top pathways: 仅用于热图富集注释
    #
    # 每个细胞类型、每个 ONTOLOGY 分别取 Top N
    # BP/CC/MF 合并到 GO 注释；KEGG 独立注释
    ########################################
    enrich_top <- enrich_all %>%
        dplyr::filter(group %in% cluster_map$group[cluster_map$in_heatmap]) %>%
        dplyr::mutate(group = factor(group, levels = cluster_map$group),ONTOLOGY = factor(ONTOLOGY, levels = entich_type)) %>%
        dplyr::group_by(group, ONTOLOGY) %>% dplyr::arrange(.data[[enrichpname]], pvalue, ID,.by_group = TRUE)

    if(!is.null(pathway_topn)){
        enrich_top <- enrich_top %>% dplyr::slice_head(n = pathway_topn)
    }

    enrich_top <- enrich_top %>% dplyr::ungroup() %>% dplyr::mutate(group = as.character(group),ONTOLOGY = as.character(ONTOLOGY))

    enrich_go_top <- enrich_top %>% dplyr::filter(ONTOLOGY %in% c("BP","CC","MF"))

    enrich_kegg_top <- enrich_top %>% dplyr::filter(ONTOLOGY == "KEGG")

    ########################################
    # 转换为 ClusterGVis 注释格式
    #
    # group, Description, pvalue, ratio
    # bioBulkR 的 GeneRatio 已经是数值比例（0~1）
    # 转换为 ClusterGVis 使用的百分比（0~100）
    ########################################
    prepare_enrich <- function(data){
        if(nrow(data) == 0){
            return(NULL)
        }

        # GO 和 KEGG 的绘图标签统一添加富集类型前缀
        anno <- data %>%
            dplyr::transmute(group = as.character(group),
                             Description = paste0("[", ONTOLOGY, "] ", Description),
                             pvalue = .data[[enrichpname]],
                             ratio = as.numeric(GeneRatio) * 100
                            )

        if(anyNA(anno$ratio) || any(!is.finite(anno$ratio))){
            stop("GeneRatio must be numeric as returned by bioBulkR::enrich_go_kegg().")
        }

        return(anno)
    }

    enrich <- prepare_enrich(enrich_go_top)
    enrich.kegg <- prepare_enrich(enrich_kegg_top)

    ########################################
    # colors
    #
    # 组间热图的列、区块和通路使用同一组颜色
    ########################################
    colors_blocks <- NULL
    colors_columns <- NULL

    if(is.null(group_colors) && heatmap_by != celltype){
        group_colors <- setNames(
            basicR::get_colors(number = 10.1, package = "ggsci", name = "jco")[seq_along(heatmap_levels)],
            heatmap_levels
        )
    }

    if(is.null(group_colors)){
        colors_all <- c(basicR::get_colors(number = 10.1, package = "ggsci", name = "jco"),basicR::get_colors(number = 100.1))
        colors_all <- rep(colors_all, length.out = nrow(cluster_map))
    }else{
        color_names <- if(heatmap_by != celltype) cluster_map$enrichment_group else cluster_map$celltype
        colors_all <- unname(group_colors[color_names])
        colors_blocks <- colors_all[cluster_map$in_heatmap]
    }

    if(!is.null(group_colors)){
        colors_columns <- unname(group_colors[heatmap_columns])
    }

    colors_all <- setNames(colors_all,cluster_map$group)

    colors_go <- if(is.null(enrich)) NULL else unname(colors_all[enrich$group])
    colors_kegg <- if(is.null(enrich.kegg)) NULL else unname(colors_all[enrich.kegg$group])
    plot_blocks <- cluster_map[cluster_map$in_heatmap, , drop = FALSE]
    show_go_bar <- !is.null(enrich) && all(plot_blocks$group %in% enrich$group)
    row_titles <- if(group_comparison) block_info$cluster[plot_blocks$block_key] else plot_blocks$group
    heatmap_width <- if(heatmap_by != celltype) grid::unit(6 * length(heatmap_columns), "mm") else NULL
    trend_color <- "#CC3333"
    go_bar_lwd <- 8

    ########################################
    # visCluster
    ########################################

    # visCluster 按区块编号排列矩阵，额外的基因标签使用相同的行顺序。
    plot_order <- order(as.integer(as.character(st_data$wide.res$cluster)))
    heatmap_matrix <- heatmap_matrix[plot_order, , drop = FALSE]
    rownames(heatmap_matrix) <- st_data$wide.res$gene[plot_order]
    row_blocks <- factor(paste0("C", st_data$wide.res$cluster[plot_order]), levels = plot_blocks$group)
    aligned_rows <- split(seq_len(nrow(heatmap_matrix)), row_blocks)
    mark_rows <- match(markGenes, rownames(heatmap_matrix))
    gene_annotation <- NULL
    if(group_comparison && length(mark_rows) > 0L){
        # 按绘制顺序在各组自己的区块内排标签，连接线指向聚类后的热图行。
        gene_style <- grid::gpar(fontsize = 10, fontface = "italic")
        gene_width <- grid::grobWidth(grid::textGrob(markGenes, gp = gene_style)) + grid::unit(5, "mm")
        gene_annotation <- ComplexHeatmap::anno_block(
            align_to = aligned_rows, which = "row", width = gene_width,
            panel_fun = function(index, nm){
                marked <- which(index %in% mark_rows)
                if(length(marked) == 0L){
                    return(invisible(NULL))
                }
                genes <- rownames(heatmap_matrix)[index[marked]]
                row_pos <- (marked - 0.5) / length(index)
                height_pt <- grid::convertHeight(grid::unit(1, "npc"), "points", valueOnly = TRUE)
                fontsize <- min(10, 0.85 * height_pt / length(genes))
                gap <- 1.15 * fontsize / height_pt
                offsets <- (seq_along(genes) - 1L) * gap
                # 保持标签顺序和最小间距，避免标签跨到相邻组。
                label_pos <- stats::isoreg(row_pos - offsets)$yf
                label_pos <- pmin(pmax(label_pos, gap / 2), 1 - max(offsets) - gap / 2) + offsets
                edge <- grid::unit(1, "npc")
                grid::grid.segments(edge, 1 - row_pos, edge - grid::unit(1, "mm"), 1 - row_pos)
                grid::grid.segments(edge - grid::unit(1, "mm"), 1 - row_pos,
                                    edge - grid::unit(3, "mm"), 1 - label_pos)
                grid::grid.segments(edge - grid::unit(3, "mm"), 1 - label_pos,
                                    edge - grid::unit(4, "mm"), 1 - label_pos)
                grid::grid.text(genes, x = edge - grid::unit(4.5, "mm"), y = 1 - label_pos,
                                just = "right",
                                gp = grid::gpar(col = colors_all[nm], fontsize = fontsize, fontface = "italic"))
            }
        )
    }

    # 在当前设备上重新计算布局，避免导出时复用预览画布的尺寸。
    # basicR::save_figure() 会在每个导出设备内调用这个函数。
    draw_plot <- function(){
        plot_size <- grDevices::dev.size("in")
        withr::local_options(list(repr.plot.width = plot_size[1], repr.plot.height = plot_size[2]))

        ClusterGVis::visCluster(
            object = st_data,
            plot.type = "both",
            htColList = heatmap_palette,
            heatmap_legend_param = heatmap_legend,
            row_title = row_titles,
            width = heatmap_width,
            column_names_rot = 45,
            show_row_dend = FALSE,
            markGenes = if(group_comparison || length(markGenes) == 0L) NULL else markGenes,
            rowAnnotationObj = if(is.null(gene_annotation)) NULL else list(Genes = gene_annotation),
            markGenes.side = "left",
            ct.anno.col = colors_blocks,
            sample.col = colors_columns,
            annoTerm.data = enrich,
            go.col = colors_go,
            by.go = "anno_block",
            line.side = "left",
            mlineCol = trend_color,
            cluster.order = sort(cluster_check$block_id),
            annoKegg.data = enrich.kegg,
            kegg.col = colors_kegg,
            by.kegg = "anno_block",
            add.bar = show_go_bar,
            barWidth = go_bar_lwd,
            wordWrap = FALSE,
            addNewLine = FALSE
        )
    }
    draw_plot()


    ########################################
    # return
    ########################################

    format_genes <- function(data){
        if(group_comparison){
            data <- data %>% dplyr::mutate(celltype = block_info$celltype[block_key],
                                           enrichment_group = block_info$enrichment_group[block_key],
                                           cluster = block_info$cluster[block_key])
        }
        dplyr::select(data, -block_key)
    }
    if(group_comparison){
        enrich_all$cluster <- block_info$cluster[cluster_map$block_key[match(enrich_all$group, cluster_map$group)]]
    }

    return(
        list(plot = draw_plot,
             result = list(DEGs_all = format_genes(seurat_markers_all),
                           DEGs_enrich = format_genes(seurat_markers_enrich),
                           TopGenes = format_genes(seurat_markers_top),
                           DEGs_heatmap = format_genes(seurat_markers_heatmap),
                           enrichAll = enrich_all
                           )
            )
    )
}
