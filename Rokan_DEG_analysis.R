##############################################################################
# Анализ дифференциальной экспрессии генов (ДЭГ)
# Данные: 02_rokan_counts.txt
#   Rokan et al., Cell Reports 2025 – меланома YUMM1.7, серийные пассажи
#   YUMM17 -> F0 -> F1 -> F2 -> N2_1 -> N2_2 -> N2_3 -> BALBc_1 -> BALBc_2
# Фильтрация, нормализация, VST,корреляции, PCA/MDS, heatmap, DESeq2 Wald / LRT,
# сравнение с edgeR QLF и limma-voom).
#
# Что важно знать про файл:
#  * кодировка cp1251 (а не UTF-8), переводы строк CRLF;
#  * Excel «съел» часть имён генов (Sept1 -> "сен.01", March1 -> "мар.01");
#  * 22 имени генов встречаются дважды -> строки идентифицируем по gene_id;
#  * в файле 36 образцов; в статье F2 n=5, а здесь 8 (F2_A2/B2/C2 – лишние).
##############################################################################


#### 0. Библиотеки ###########################################################
# Установка (раскомментировать при необходимости):
# if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("DESeq2", "edgeR", "limma"))
# install.packages(c("tidyverse", "pheatmap", "RColorBrewer", "ggrepel", "ashr"))

suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
  library(edgeR)
  library(limma)
  library(pheatmap)
  library(RColorBrewer)
  library(ggrepel)
})
# MASS (isoMDS) идёт вместе с R; не подключаем целиком, чтобы MASS::select
# не перекрывал dplyr::select.


#### 1. Параметры ############################################################
working_dir <- "~/Desktop/02_rokan/"    # папка, где лежит 02_rokan_counts.txt
setwd(working_dir)

counts_file   <- "02_rokan_counts.txt"
out_dir       <- "Rokan_DEG_results"
dir.create(out_dir, showWarnings = FALSE)

ref_group     <- "YUMM17"               # референс, как в статье (все пассажи vs YUMM1.7)
padj_cut      <- 0.05                   # FDR 5% (как в статье)
lfc_cut       <- 1                      # доп. порог |log2FC| для volcano / heatmap
drop_F2_extra <- TRUE                   # убрать F2_A2, F2_B2, F2_C2 (в статье F2: n = 5)
n_top_pca     <- 2000                   # число самых вариабельных генов для PCA
main_num      <- "BALBc_2"              # основной контраст: BALBc_2 vs YUMM17
main_den      <- "YUMM17"

group_levels  <- c("YUMM17", "F0", "F1", "F2", "N2_1", "N2_2", "N2_3",
                   "BALBc_1", "BALBc_2")
grp_col <- setNames(hcl.colors(length(group_levels), "Zissou 1"), group_levels)

set.seed(23)

# Показать график в сессии и сохранить в файл (ggplot или pheatmap)
show_and_save <- function(p, file, w = 8, h = 6) {
  if (inherits(p, "pheatmap")) {
    grid::grid.newpage(); grid::grid.draw(p$gtable)
    pdf(file, width = w, height = h); grid::grid.draw(p$gtable); invisible(dev.off())
  } else {
    print(p); ggsave(file, p, width = w, height = h)
  }
}


#### 2. Чтение каунтов и аннотации ###########################################
raw <- read.delim(counts_file, sep = "\t", header = TRUE, check.names = FALSE,
                  stringsAsFactors = FALSE, quote = "", fileEncoding = "cp1251")
dim(raw)                                 # 30571 генов x (2 + 36 образцов)
stopifnot(!anyDuplicated(raw$gene_id))

# --- аннотация генов ---
ann <- raw[, c("gene_id", "gene_name")]

# Починка имён, испорченных Excel (в cp1251: "сен" = Sep, "мар" = Mar):
#   сен.01 -> Sept1,  мар.11 -> March11 ...
# (\u-escape, чтобы скрипт не зависел от кодировки самого файла .R)
ann$gene_name <- sub("^\u0441\u0435\u043d\\.0*([0-9]+)$", "Sept\\1",  ann$gene_name)
ann$gene_name <- sub("^\u043c\u0430\u0440\\.0*([0-9]+)$", "March\\1", ann$gene_name)
sum(grepl("[^ -~]", ann$gene_name))      # должно быть 0 (нет «странных» символов)

# Повторяющиеся имена (например, Aldoa, Gcat, Dpep2 ...) и неоднозначные
# March1/March2 (могут быть и Marc1/Marc2) -> уникальный символ = имя|ENSMUSG
dup_name <- duplicated(ann$gene_name) | duplicated(ann$gene_name, fromLast = TRUE)
ann$symbol <- ifelse(dup_name, paste0(ann$gene_name, "|", ann$gene_id), ann$gene_name)
stopifnot(!anyDuplicated(ann$symbol))

# --- матрица каунтов: строки = gene_id (уникальны), столбцы = образцы ---
raw_counts <- as.matrix(raw[, grep("\\.counts$", colnames(raw))])
storage.mode(raw_counts) <- "integer"
rownames(raw_counts) <- raw$gene_id
colnames(raw_counts) <- sub("\\.counts$", "", colnames(raw_counts))
stopifnot(!anyNA(raw_counts), all(raw_counts >= 0))
dim(raw_counts)                          # 30571 x 36


#### 3. Метаданные (из названий образцов) ####################################
metadata <- tibble(name = colnames(raw_counts)) %>%
  mutate(
    group = case_when(
      str_detect(name, "^YUMM17")  ~ "YUMM17",
      str_detect(name, "^F0_")     ~ "F0",
      str_detect(name, "^F1_")     ~ "F1",
      str_detect(name, "^F2_")     ~ "F2",
      str_detect(name, "^N2_1")    ~ "N2_1",
      str_detect(name, "^N2_2")    ~ "N2_2",
      str_detect(name, "^N2_3")    ~ "N2_3",
      str_detect(name, "^BALBc_1") ~ "BALBc_1",
      str_detect(name, "^BALBc_2") ~ "BALBc_2"),
    group    = factor(group, levels = group_levels),
    stage    = case_when(group %in% c("YUMM17", "F0", "F1", "F2") ~ "early",
                         group %in% c("N2_1", "N2_2", "N2_3")     ~ "N2",
                         TRUE                                     ~ "BALBc"),
    F2_extra = name %in% c("F2_A2", "F2_B2", "F2_C2")) %>%
  as.data.frame()
rownames(metadata) <- metadata$name
stopifnot(!anyNA(metadata$group))
table(metadata$group)                    # YUMM17 3, F0 4, F1 5, F2 8, N2_1 5, N2_2 3, N2_3 2, BALBc_1 4, BALBc_2 2

ann_col <- metadata[, "group", drop = FALSE]
ann_colors <- list(group = grp_col)


#### 4. QC на ВСЕХ 36 образцах (как в AnTrD_Practice4) ########################

## 4.1 Размеры библиотек
libsize <- tibble(name = metadata$name, group = metadata$group,
                  million_reads = colSums(raw_counts) / 1e6)
p <- ggplot(libsize, aes(x = name, y = million_reads, fill = group)) +
  geom_col() + scale_fill_manual(values = grp_col) +
  theme_bw() + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
  labs(x = NULL, y = "Counts, millions")
show_and_save(p, file.path(out_dir, "01_library_sizes.pdf"), 9, 4)

## 4.2 Корреляции между образцами – сырые каунты, без фильтрации
PCC_raw_nofilt <- cor(raw_counts, method = "pearson")
SCC_raw_nofilt <- cor(raw_counts, method = "spearman")
show_and_save(pheatmap(PCC_raw_nofilt, annotation_col = ann_col, annotation_colors = ann_colors,
                       main = "Pearson, raw counts, no filter", silent = TRUE),
              file.path(out_dir, "02_cor_pearson_raw_nofilt.pdf"), 9, 8)
show_and_save(pheatmap(SCC_raw_nofilt, annotation_col = ann_col, annotation_colors = ann_colors,
                       main = "Spearman, raw counts, no filter", silent = TRUE),
              file.path(out_dir, "03_cor_spearman_raw_nofilt.pdf"), 9, 8)

## 4.3 DESeq2-объект, нормализация (median-of-ratios, MRN) и фильтрация генов
dds_all <- DESeqDataSetFromMatrix(countData = raw_counts, colData = metadata,
                                  design = ~ group)
dds_all <- estimateSizeFactors(dds_all)
round(sizeFactors(dds_all), 2)

# Фильтрация слабо экспрессированных генов edgeR::filterByExpr.
# Простой вариант: idx <- rowSums(raw_counts >= 5) >= 3
idx <- edgeR::filterByExpr(counts(dds_all, normalized = TRUE),
                           design = model.matrix(~ group, metadata))
table(idx)
dds_all <- dds_all[idx, ]

# Проверка контаминации иммунными клетками хозяина (как в статье, Fig. S7B):
# Ptprc (CD45) должен быть ~0, Rpl5 – стабильный housekeeping
nc_all <- counts(dds_all, normalized = TRUE)
chk <- c("Ptprc", "Rpl5")
sapply(chk, function(g) tapply(nc_all[ann$gene_id[match(g, ann$symbol)], ],
                               metadata$group, mean)) %>% round(1)

## 4.4 VST и корреляции после нормализации
vsd_all <- assay(varianceStabilizingTransformation(dds_all))
PCC_vsd <- cor(vsd_all, method = "pearson")
SCC_vsd <- cor(vsd_all, method = "spearman")
show_and_save(pheatmap(PCC_vsd, annotation_col = ann_col, annotation_colors = ann_colors,
                       main = "Pearson, VST, filtered", silent = TRUE),
              file.path(out_dir, "04_cor_pearson_vst.pdf"), 9, 8)
show_and_save(pheatmap(SCC_vsd, annotation_col = ann_col, annotation_colors = ann_colors,
                       main = "Spearman, VST, filtered", silent = TRUE),
              file.path(out_dir, "05_cor_spearman_vst.pdf"), 9, 8)

## 4.5 PCA (топ вариабельных генов по SD)
top_genes <- names(sort(apply(vsd_all, 1, sd), decreasing = TRUE))[seq_len(n_top_pca)]
pca     <- prcomp(t(vsd_all[top_genes, ]))
var_exp <- round(100 * summary(pca)$importance[2, ], 1)
pca_df  <- data.frame(pca$x[, 1:3], metadata[rownames(pca$x), ])

pca_plot <- function(x, y) {
  ggplot(pca_df, aes(x = .data[[x]], y = .data[[y]], color = group,
                     shape = F2_extra, label = name)) +
    geom_point(size = 3) + geom_text_repel(size = 3, show.legend = FALSE, max.overlaps = Inf) +
    scale_color_manual(values = grp_col) + scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17)) +
    xlab(paste0(x, " ", var_exp[x], "%")) + ylab(paste0(y, " ", var_exp[y], "%")) +
    theme_bw()
}
show_and_save(pca_plot("PC1", "PC2"), file.path(out_dir, "06_PCA_PC1_PC2_all.pdf"), 8, 6)
show_and_save(pca_plot("PC1", "PC3"), file.path(out_dir, "07_PCA_PC1_PC3_all.pdf"), 8, 6)
# На PC3 образцы F2_A2/B2/C2 (треугольники) отделяются от остальных F2 –
# повод исключить их из ДЭГ (в статье для F2 n = 5).

## 4.6 MDS: классический (cmdscale) и неметрический (isoMDS)
d      <- dist(t(vsd_all))
fit_c  <- cmdscale(d, eig = TRUE, k = 2)
fit_nm <- MASS::isoMDS(d, k = 2, trace = FALSE)
mds_df <- bind_rows(
  data.frame(MDS1 = fit_c$points[, 1],  MDS2 = fit_c$points[, 2],  method = "classical MDS"),
  data.frame(MDS1 = fit_nm$points[, 1], MDS2 = fit_nm$points[, 2], method = "non-metric MDS")) %>%
  mutate(name = rep(rownames(fit_c$points), 2),
         group = rep(metadata[rownames(fit_c$points), "group"], 2))
p <- ggplot(mds_df, aes(MDS1, MDS2, color = group, label = name)) +
  geom_point(size = 2) + geom_text_repel(size = 2.5, show.legend = FALSE, max.overlaps = Inf) +
  facet_wrap(~ method, scales = "free") + scale_color_manual(values = grp_col) + theme_bw()
show_and_save(p, file.path(out_dir, "08_MDS_all.pdf"), 12, 5)

## 4.7 Heatmap 25% генов с наибольшим коэффициентом вариации (как в практике)
calc_CV <- function(x) sd(x) / mean(x)
CV_dat  <- apply(vsd_all, 1, calc_CV)
GOI     <- names(CV_dat)[CV_dat > quantile(CV_dat, 0.75)]
show_and_save(
  pheatmap(vsd_all[GOI, ], scale = "row", show_rownames = FALSE, show_colnames = TRUE,
           border_color = NA, clustering_method = "average",
           clustering_distance_rows = "correlation", clustering_distance_cols = "correlation",
           breaks = seq(-3, 3, 0.05),
           color = colorRampPalette(rev(brewer.pal(8, "RdYlBu")))(120),
           annotation_col = ann_col, annotation_colors = ann_colors, silent = TRUE),
  file.path(out_dir, "09_heatmap_top25pct_CV.pdf"), 9, 8)


#### 5. Итоговый DESeq2-объект для ДЭГ #######################################
drop_samples <- if (drop_F2_extra) metadata$name[metadata$F2_extra] else character(0)
keep     <- !(colnames(raw_counts) %in% drop_samples)
meta_f   <- droplevels(metadata[keep, ])
message("Образцов в ДЭГ: ", sum(keep), "; исключены: ", paste(drop_samples, collapse = ", "))
table(meta_f$group)

dds <- DESeqDataSetFromMatrix(countData = raw_counts[, keep], colData = meta_f,
                              design = ~ group)
dds$group <- relevel(dds$group, ref = ref_group)       # референс = YUMM17

dds <- estimateSizeFactors(dds)
idx <- edgeR::filterByExpr(counts(dds, normalized = TRUE),
                           design = model.matrix(~ group, colData(dds)))
dds <- dds[idx, ]
message("Генов после фильтрации: ", nrow(dds))

# Вся магия: size factors -> дисперсии (shrinkage к тренду) -> NB GLM -> Wald
dds <- DESeq(dds)
resultsNames(dds)
plotDispEsts(dds)

vsd <- assay(varianceStabilizingTransformation(dds))   # для визуализации
norm_counts <- counts(dds, normalized = TRUE)

# PCA после исключения лишних образцов
top_genes <- names(sort(apply(vsd, 1, sd), decreasing = TRUE))[seq_len(n_top_pca)]
pca     <- prcomp(t(vsd[top_genes, ]))
var_exp <- round(100 * summary(pca)$importance[2, ], 1)
pca_df  <- data.frame(pca$x[, 1:3], meta_f[rownames(pca$x), ])
show_and_save(pca_plot("PC1", "PC2"), file.path(out_dir, "10_PCA_PC1_PC2_final.pdf"), 8, 6)


#### 6. Wald-тест: каждый пассаж vs YUMM17 (как в статье) + доп. контрасты ####
shrink_type <- if (requireNamespace("ashr", quietly = TRUE)) "ashr" else "normal"
message("lfcShrink type: ", shrink_type)

get_res <- function(num, den) {
  res <- results(dds, contrast = c("group", num, den), alpha = padj_cut)
  shr <- suppressMessages(lfcShrink(dds, contrast = c("group", num, den), res = res,
                                    type = shrink_type))
  tibble(gene_id    = rownames(res),
         baseMean   = res$baseMean,
         log2FC_mle = res$log2FoldChange,       # без shrinkage
         log2FC     = shr$log2FoldChange,       # со shrinkage (использовать для рейтинга/графиков)
         lfcSE      = res$lfcSE,
         stat       = res$stat,
         pvalue     = res$pvalue,
         padj       = res$padj) %>%               # BH-FDR (независимая фильтрация)
    left_join(ann, by = "gene_id") %>%
    mutate(contrast  = paste0(num, "_vs_", den),
           direction = case_when(padj < padj_cut & log2FC > 0 ~ "up",
                                 padj < padj_cut & log2FC < 0 ~ "down",
                                 TRUE ~ "ns")) %>%
    arrange(padj)
}

contrast_list <- c(
  setNames(lapply(setdiff(group_levels, ref_group), function(g) c(g, ref_group)),
           paste0(setdiff(group_levels, ref_group), "_vs_", ref_group)),
  list(BALBc_2_vs_F0 = c("BALBc_2", "F0"),    # поздний пассаж vs «ранний» опухолевый
       N2_1_vs_F2    = c("N2_1", "F2")))      # скачок на N2_1

res_list <- lapply(contrast_list, function(x) get_res(x[1], x[2]))
res_all  <- bind_rows(res_list)

# Сводка: число ДЭГ при FDR < 5% (и с доп. порогом по |log2FC|)
deg_summary <- res_all %>%
  group_by(contrast) %>%
  summarise(up        = sum(direction == "up",   na.rm = TRUE),
            down      = sum(direction == "down", na.rm = TRUE),
            up_lfc    = sum(direction == "up"   & abs(log2FC) >= lfc_cut, na.rm = TRUE),
            down_lfc  = sum(direction == "down" & abs(log2FC) >= lfc_cut, na.rm = TRUE),
            .groups = "drop") %>%
  arrange(match(contrast, names(contrast_list)))
print(as.data.frame(deg_summary))
# Для сравнения, в тексте статьи (FDR 5%, vs YUMM1.7): F0 – 14 up / 0 down,
# F1 – 272 / 83, F2 – 351 / 109, N2 – 3030 / 3025. Порядок величин и «ступенька» на N2_1
# воспроизводятся; точные числа зависят от фильтрации и набора образцов.

## Число ДЭГ по пассажам – «ступенька» на N2_1
p <- deg_summary %>%
  filter(str_detect(contrast, paste0("_vs_", ref_group, "$"))) %>%
  mutate(passage = factor(sub(paste0("_vs_", ref_group), "", contrast), levels = group_levels),
         down = -down) %>%
  pivot_longer(c(up, down), names_to = "direction", values_to = "n") %>%
  ggplot(aes(passage, n, fill = direction)) + geom_col() +
  scale_fill_manual(values = c(up = "firebrick", down = "steelblue")) +
  labs(x = NULL, y = paste0("Number of DEGs (FDR < ", padj_cut, ") vs ", ref_group)) + theme_bw()
show_and_save(p, file.path(out_dir, "11_DEG_counts_by_passage.pdf"), 7, 4.5)

## MA-plot и volcano для основного контраста
main_name <- paste0(main_num, "_vs_", main_den)
res_main  <- res_list[[main_name]]

p <- res_main %>% filter(!is.na(padj)) %>%
  ggplot(aes(log10(baseMean + 1), log2FC, color = direction)) +
  geom_point(size = 0.5, alpha = 0.5) +
  scale_color_manual(values = c(up = "firebrick", down = "steelblue", ns = "grey70")) +
  geom_hline(yintercept = 0) + theme_bw() + ggtitle(paste("MA:", main_name))
show_and_save(p, file.path(out_dir, "12_MA_main.pdf"), 6, 5)

key_genes <- c("Ddx58", "Cd274", "Cxcl10", "Ccl5", "H2-Q7", "H2-Q4", "H2-K1", "H2-D1",
               "Lgals9", "Cd276", "B2m", "Tap1")      # гены из Fig. 1, 3 и S8 статьи
volc <- res_main %>% filter(!is.na(padj)) %>%
  mutate(nlogp = -log10(pmax(padj, 1e-300)),
         label = ifelse((rank(padj, ties.method = "first") <= 15 & abs(log2FC) >= lfc_cut) |
                          symbol %in% key_genes, symbol, NA))
p <- ggplot(volc, aes(log2FC, nlogp, color = direction, label = label)) +
  geom_point(size = 0.6, alpha = 0.5) +
  geom_text_repel(color = "black", size = 3, na.rm = TRUE, max.overlaps = Inf) +
  scale_color_manual(values = c(up = "firebrick", down = "steelblue", ns = "grey70")) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed") +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dashed") +
  labs(y = "-log10(padj)", title = paste("Volcano:", main_name)) + theme_bw()
show_and_save(p, file.path(out_dir, "13_volcano_main.pdf"), 7, 6)

## Heatmap топ-ДЭГ основного контраста (VST, z-score по строкам, колонки по пассажам)
top_deg <- res_main %>% filter(direction != "ns", abs(log2FC) >= lfc_cut) %>%
  slice_head(n = 100) %>% pull(gene_id)
col_ord <- order(meta_f$group)
show_and_save(
  pheatmap(vsd[top_deg, col_ord], scale = "row", cluster_cols = FALSE,
           show_rownames = FALSE, border_color = NA, clustering_method = "average",
           clustering_distance_rows = "correlation",
           breaks = seq(-3, 3, 0.05),
           color = colorRampPalette(rev(brewer.pal(8, "RdYlBu")))(120),
           annotation_col = meta_f[, "group", drop = FALSE], annotation_colors = ann_colors,
           main = paste("Top-100 DEGs,", main_name), silent = TRUE),
  file.path(out_dir, "14_heatmap_top100_DEG.pdf"), 9, 8)

## Ключевые гены статьи (RIG-I, PD-L1, Cxcl10, Ccl5, MHC-I, Qa-1 ...): VST по группам
key_ids <- setNames(ann$gene_id[match(key_genes, ann$symbol)], key_genes)
if (anyNA(key_ids)) message("Нет в данных: ", paste(names(key_ids)[is.na(key_ids)], collapse = ", "))
key_ids <- key_ids[!is.na(key_ids)]
key_ids <- key_ids[key_ids %in% rownames(vsd)]
key_df <- as.data.frame(t(vsd[key_ids, , drop = FALSE])) %>%
  setNames(names(key_ids)) %>%
  rownames_to_column("name") %>%
  left_join(meta_f[, c("name", "group")], by = "name") %>%
  pivot_longer(-c(name, group), names_to = "gene", values_to = "vst")
p <- ggplot(key_df, aes(group, vst, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) + geom_jitter(width = 0.15, size = 1) +
  facet_wrap(~ gene, scales = "free_y") + scale_fill_manual(values = grp_col) +
  theme_bw() + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
                     legend.position = "none") + labs(x = NULL, y = "VST")
show_and_save(p, file.path(out_dir, "15_key_genes_VST.pdf"), 11, 8)

# Положение ключевых генов в основном контрасте
res_main %>% filter(symbol %in% key_genes) %>%
  dplyr::select(symbol, baseMean, log2FC, padj, direction) %>% as.data.frame() %>% print()


#### 7. LRT: меняется ли ген хоть где-то по пассажам ####
# Полная модель ~group vs урезанная ~1; тестируется фактор целиком
dds_lrt <- DESeq(dds, test = "LRT", reduced = ~ 1)
res_lrt <- results(dds_lrt, alpha = padj_cut) %>%
  as.data.frame() %>% rownames_to_column("gene_id") %>%
  left_join(ann, by = "gene_id") %>% arrange(padj)
sum(res_lrt$padj < padj_cut, na.rm = TRUE)               # число генов, меняющихся по пассажам


#### 8. Сравнение методов на основном контрасте: DESeq2 vs edgeR QLF vs limma-voom ####
cts    <- counts(dds)                                    # уже отфильтрованные сырые каунты
design <- model.matrix(~ 0 + group, data = as.data.frame(colData(dds)))
colnames(design) <- levels(dds$group)
con <- makeContrasts(contrasts = paste0(main_num, " - ", main_den), levels = design)

y <- DGEList(counts = cts, group = dds$group)
y <- calcNormFactors(y)                                  # TMM

# edgeR: NB GLM + quasi-likelihood F-test (QLF)
y_e  <- estimateDisp(y, design)
fit  <- glmQLFit(y_e, design, robust = TRUE)
qlf  <- glmQLFTest(fit, contrast = con)
res_edger <- topTags(qlf, n = Inf)$table %>% rownames_to_column("gene_id")

# limma-voom: веса precision weights + линейная модель + empirical Bayes
v       <- voom(y, design, plot = TRUE)
fit_v   <- eBayes(contrasts.fit(lmFit(v, design), con))
res_voom <- topTable(fit_v, number = Inf, adjust.method = "BH") %>% rownames_to_column("gene_id")
# (limma-trend: eBayes(lmFit(cpm(y, log = TRUE, prior.count = 3), design) ..., trend = TRUE))

sets <- list(DESeq2 = res_main$gene_id[which(res_main$padj < padj_cut)],
             edgeR  = res_edger$gene_id[res_edger$FDR < padj_cut],
             limma_voom = res_voom$gene_id[res_voom$adj.P.Val < padj_cut])
sapply(sets, length)
membership <- sapply(sets, function(s) rownames(dds) %in% s)
sort(table(apply(membership, 1, function(r) if (any(r)) paste(names(sets)[r], collapse = " + ") else "none")),
     decreasing = TRUE)                                   # пересечения методов

cmp <- res_main %>% dplyr::select(gene_id, DESeq2 = log2FC) %>%
  inner_join(res_edger %>% dplyr::select(gene_id, edgeR = logFC), by = "gene_id") %>%
  inner_join(res_voom  %>% dplyr::select(gene_id, limma_voom = logFC), by = "gene_id")
cor(cmp[, -1], use = "complete.obs", method = "spearman") # согласие log2FC между методами


#### 9. Сохранение результатов ###############################################
write_tsv(res_all,  file.path(out_dir, "DESeq2_Wald_all_contrasts.tsv"))
for (nm in names(res_list))
  write_tsv(filter(res_list[[nm]], direction != "ns"),
            file.path(out_dir, paste0("DEG_", nm, ".tsv")))
write_tsv(deg_summary, file.path(out_dir, "DEG_summary.tsv"))
write_tsv(res_lrt,     file.path(out_dir, "DESeq2_LRT_groups.tsv"))
write_tsv(res_edger,   file.path(out_dir, paste0("edgeR_QLF_", main_name, ".tsv")))
write_tsv(res_voom,    file.path(out_dir, paste0("limma_voom_", main_name, ".tsv")))
write_tsv(as_tibble(norm_counts, rownames = "gene_id") %>% left_join(ann, by = "gene_id"),
          file.path(out_dir, "normalized_counts_MRN.tsv"))
write_tsv(as_tibble(vsd, rownames = "gene_id") %>% left_join(ann, by = "gene_id"),
          file.path(out_dir, "VST_matrix.tsv"))
saveRDS(dds, file.path(out_dir, "dds.rds"))
