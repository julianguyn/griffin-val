# reference: https://www.nature.com/articles/s41467-022-35076-w/figures/4

# load libraries
suppressPackageStartupMessages({
    library(readxl)
    library(data.table)
    library(ggplot2)
    library(reshape2)
    library(patchwork)
})

source("workflow/scripts/utils/palettes.R")

###########################################################
# Load in data
###########################################################

dir <- "data/rawdata/cfDNA/"
files <- list.files(
    dir,
    recursive = TRUE,
    pattern = "GC_corrected.coverage.tsv"
)

# get covergage across positions
cov <- data.frame()
for (file in files) {
    df <- fread(paste0(dir, "/", file), data.table = FALSE)
    df <- df[, c("sample", "site_name", names(df)[1:132])] |> as.data.frame()
    cov <- rbind(cov, df)
}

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
# Plot coverage plots
###########################################################

# format data for plotting
site_labels <- c(
    "ER_positive_non_hematopoietic" = "ER+ specific sites",
    "ER_negative_non_hematopoietic" = "ER- specific sites"
)

toPlot <- cov[cov$site_name %in% names(site_labels),]
toPlot <- toPlot[toPlot$sample %in% meta$Sample[which(meta$Tumour_Fraction >= 0.1)],]

toPlot <- reshape2::melt(
    toPlot,
    id.vars = c("sample", "site_name"),
    variable.name = "position",
    value.name = "coverage"
)
toPlot$position <- as.numeric(as.character(toPlot$position))

# re-centre: signal is offset by +250 bp (likely peak start used as the site position)
# plot only, does not correct the Griffin features. remove once Griffin is rerun
toPlot$position <- toPlot$position - 250
toPlot <- toPlot[abs(toPlot$position) <= 725,]
toPlot$site <- factor(site_labels[toPlot$site_name], levels = site_labels)

subtype <- meta$subtype[match(toPlot$sample, meta$Sample)]
toPlot$er_status <- ifelse(subtype == "ER+", "ER+", "ER-")

# get median and IQR across samples at each position (as in the paper)
summ <- as.data.table(toPlot)[, .(
    median = median(coverage),
    q25 = quantile(coverage, 0.25),
    q75 = quantile(coverage, 0.75)
), by = .(site, er_status, position)]

# labels for legend and number of sites
n_samples <- tapply(toPlot$sample, toPlot$er_status, function(x) length(unique(x)))
er_labels <- sprintf("%s (%d samples)", names(er_pal), n_samples[names(er_pal)])
n_sites <- data.frame(
    site = factor(site_labels, levels = site_labels),
    label = c("n=18,240 sites", "n=19,347 sites")
)

p <- ggplot(summ, aes(x = position)) +
    geom_ribbon(aes(ymin = q25, ymax = q75, fill = er_status), alpha = 0.3) +
    geom_line(aes(y = median, color = er_status), linewidth = 1) +
    geom_text(
        data = n_sites, aes(x = Inf, y = Inf, label = label),
        hjust = 1.1, vjust = 2, size = 3
    ) +
    facet_wrap(~ site, ncol = 2) +
    scale_color_manual(NULL, values = er_pal, breaks = names(er_pal), labels = er_labels) +
    scale_fill_manual(NULL, values = er_pal, breaks = names(er_pal), labels = er_labels) +
    scale_x_continuous(breaks = c(-725, 0, 725), limits = c(-725, 725)) +
    theme_classic() +
    theme(
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
        axis.line = element_blank(),
        strip.background = element_blank(),
        strip.text = element_text(size = 12),
        panel.spacing = unit(1, "cm"),
        legend.key.size = unit(0.5, 'cm')
    ) +
    labs(
        y = "Normalized coverage",
        x = "Distance from site"
    )

filename <- "data/results/coverage.png"
ggsave(filename, p, width = 9, height = 4)
