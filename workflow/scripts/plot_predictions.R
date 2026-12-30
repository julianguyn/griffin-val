# reference: https://www.nature.com/articles/s41467-022-35076-w/figures/4

# load libraries
suppressPackageStartupMessages({
    library(readxl)
    library(ggplot2)
    library(patchwork)
})

source("workflow/scripts/utils/palettes.R")

###########################################################
# Load in metadata
###########################################################

# quick check reflect meta
tt <- read_excel("metadata/reflect_metadata.xlsx", sheet = 1) |> as.data.frame()

# load in REFLECT
r_meta <- read.csv("metadata/reflect_tumour_fractions.csv")

# load in CICADA
c_meta <- read.csv("metadata/cicada_metadata.csv")

# merge metadata to match results
r_meta <- r_meta[,which(colnames(r_meta) %in% c("Sample", "Tumour_Fraction", "subtype"))]
c_meta <- c_meta[,which(colnames(c_meta) %in% c("sample_id", "metrics_tf"))]
colnames(c_meta) <- colnames(r_meta)[1:2]
c_meta$subtype <- "ER+"
c_meta$Tumour_Fraction <- c_meta$Tumour_Fraction / 100

meta <- rbind(r_meta, c_meta)

###########################################################
# Load in data
###########################################################

# load in model predictions
res <- read.table("data/results/er_status_predictions.tsv", header = TRUE)
res$cohort <- sub("GriffinVal-", "", res$cohort)

# save tf and subtype
res$tf <- meta$Tumour_Fraction[match(res$sample, meta$Sample)]
res$subtype <- meta$subtype[match(res$sample, meta$Sample)]

###########################################################
# Format data for plotting
###########################################################

# helper function to split by subtype
order_subtype <- function(df, subtype) {
    df <- df[df$subtype == subtype,]
    df <- df[order(df$tf, decreasing = TRUE),]
    return(df)
}

res <- rbind(
    order_subtype(res, "ER+"),
    order_subtype(res, "HER2"),
    order_subtype(res, "TNBC")
)
res$sample <- factor(res$sample, levels = unique(res$sample))

###########################################################
# Make prediction plot
###########################################################

# cohort plot
p1 <- ggplot(res, aes(x = sample, y = 1, fill = cohort)) +
    geom_tile(color = "white") + 
    facet_wrap(~subtype, scales = "free_x", space = "free_x") +
    scale_fill_manual("Cohort", values = cohort_pal) +
    theme_void() +
    theme(legend.key.size = unit(5, "mm"), strip.text = element_blank())

# subtype plot
p2 <- ggplot(res, aes(x = sample, y = 1, fill = subtype)) +
    geom_tile(color = "white") + 
    facet_wrap(~subtype, scales = "free_x", space = "free_x") +
    scale_fill_manual("Subtype", values = subtype_pal) +
    theme_void() +
    theme(legend.key.size = unit(5, "mm"), strip.text = element_blank())

# tumour fraction plot
p3 <- ggplot(res, aes(x = sample, y = tf)) +
    geom_bar(stat = "identity", color = "black", fill = "white", linewidth = 0.4, width = 0.8) +
    geom_hline(yintercept = c(0.05), linetype = "dotted") +
    facet_wrap(~subtype, scales = "free_x", space = "free_x") +
    theme_classic() +
    theme(
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank(),
        axis.line.x = element_blank(),
        strip.text = element_blank()
    ) +
    labs(y = "Tumour\nFraction")

# probability plot
p4 <- ggplot(res, aes(x = sample, y = probability_ER_positive, color = probability_ER_positive)) +
    geom_segment(aes(xend = sample, y = 0.5, yend = probability_ER_positive), linewidth = 1.25) +
    geom_point(size = 2.5) +
    geom_hline(yintercept = 0.5) +
    facet_wrap(~subtype, scales = "free_x", space = "free_x") +
    scale_y_continuous(limits = c(0, 1), expand = c(0,0)) +
    scale_colour_gradient("Probability\nER+", high = "#2778AE", low = "#DC7F63") +
    theme_classic() +
    theme(
        axis.text.x = element_text(angle = 90, hjust = 1),
        axis.title.x = element_blank(),
        legend.key.size = unit(5, "mm"),
        strip.text = element_blank()
    ) +
    labs(y = "Probability\nER+")

p <- p1 / p2 / p3 / p4 +
    plot_layout(
        heights = c(1, 1, 3, 6),
        guides = "collect"
    ) &
    theme(legend.position = "right")

filename <- "data/results/predictions.png"
ggsave(filename, p, width = 13, height = 5)

###########################################################
# Make ROC
###########################################################

# helper function to get ROC curve and AUC for one group
get_roc <- function(df, group) {
    pred <- ROCR::prediction(
        df$probability_ER_positive,
        df$er_status,
        label.ordering = c("ER-", "ER+")
    )
    perf <- ROCR::performance(pred, "tpr", "fpr")
    auc <- ROCR::performance(pred, "auc")@y.values[[1]]

    is_pos <- df$er_status == "ER+"
    label <- sprintf(
        "%s: AUC = %.2f (%d ER+, %d ER-)", group, auc, sum(is_pos), sum(!is_pos)
    )
    data.frame(label, fpr = perf@x.values[[1]], tpr = perf@y.values[[1]])
}

# make curves
res$er_status <- ifelse(res$subtype == "ER+", "ER+", "ER-")

groups <- list(
    "All samples" = res,
    "TF >= 0.05" = res[which(res$tf >= 0.05),],
    "TF >= 0.1" = res[which(res$tf >= 0.1),]
)


curves <- do.call(rbind, Map(get_roc, groups, names(groups)))
curves$label <- factor(curves$label, levels = unique(curves$label))

p <- ggplot(curves, aes(x = fpr, y = tpr, color = label)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted") +
    geom_step(linewidth = 1.25) +
    scale_color_manual(NULL, values = c("gray", "#749C75", "#6A5D7B")) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    theme_classic() +
    theme(
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
        axis.line = element_blank(),
        axis.title.x = element_text(size = 8),
        axis.title.y = element_text(size = 8),
        legend.key.size = unit(5, "mm"),
        plot.title = element_text(hjust = 0.5, size = 10)
    ) +
    labs(
        x = "False Positive Rate",
        y = "True Positive Rate"
    ) +
    ggtitle("ER+ vs ER-")

ggsave("data/results/roc.png", p, width = 6.5, height = 3)

###########################################################
# Calculate accuracy
###########################################################

accuracy <- data.frame(
    group = names(groups),
    n = sapply(groups, nrow),
    n_correct = sapply(groups, function(df) sum(df$predicted_ER_status == df$er_status)),
    row.names = NULL
)
accuracy$accuracy <- accuracy$n_correct / accuracy$n