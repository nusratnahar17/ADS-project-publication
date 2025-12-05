#### ADS-project (+/- Arginine in Micro-oxic conditions)
# Set working directory to the folder containing spectra in .txt
setwd("D:\\new raman\\raman data\\raman data\\20251028_TM7 for publication\\Arginine")
filelist <- list.files(pattern = ".*.txt")
datalist <- lapply(filelist, function(x)read.table(x, header=T, sep = "\t")) 
# the name of certain columns
filelist <- as.data.frame(filelist)

# Create a data frame containing all spectra
combinedata <- do.call("cbind", datalist)
Ramanshift <- combinedata[,1]

# exact the Raman intensity data from the combined data by removing the odd columns
row_odd <- seq_len(ncol(combinedata)) %% 2
spectra <- combinedata[, row_odd == 0]

# annotate the filename to individual column by using the names function
names(spectra) <- t(filelist)
# plot the original plots without baseline correction
matplot(Ramanshift, spectra, type = "l")

# remove baseline
spectra <- as.matrix(t(spectra))
library(baseline)
spectra.bl<- baseline.modpolyfit(spectra, degree = 5, tol = 0.01, rep=100)

# extract the spectral information after baseline correction
spectra.corr <- t(spectra.bl[["corrected"]])

# plot the spectra after baseline correction
matplot(Ramanshift, spectra.corr, type = "l")

# annotate the filename to individual column by using the names function
spectra.corr <- as.data.frame(spectra.corr)
names(spectra.corr) <- t(filelist)
spectra.corr <- t(spectra.corr)


# normalization (through vector normalization)
X <- t(spectra.corr)
final.dataset <- scale(X, center = T, scale = T)
matplot(Ramanshift, final.dataset, type = "l")


# RPMI plus Glu (Anaerobic): columns 3 and 4

# Calculate the mean value from each group
rpm.micro <- final.dataset[, 51:100]  # RPMI plus Arg (column 1 to 6)
mean.rpm.micro <- rowMeans(rpm.micro)  # Mean Raman intensity for RPMI plus Arg

rpm.arg <- final.dataset[, 1:50]  # RPMI plus Arg (column 1 to 6)
mean.rpm.arg <- rowMeans(rpm.arg)  # Mean Raman intensity for RPMI plus Arg

# Combine the mean values for the three groups
mean.matrix <- cbind(mean.rpm.micro, mean.rpm.arg)

matplot(Ramanshift, mean.matrix, type = "l")

# Combine the mean values for the three groups
mean.matrix <- cbind(mean.rpm.micro, mean.rpm.arg)

matplot(Ramanshift, mean.matrix, type = "l")

# Function to calculate standard error
se <- function(x) sd(x) / sqrt(length(x))

# Calculate SE for each group using the same column ranges
se.rpm.micro <- apply(rpm.micro, 1, se)
#se.rpm.arg.micro <- apply(rpm.arg.micro, 1, se)
se.rpm.arg <- apply(rpm.arg, 1, se)
# Combine SE into matrix for easy access
#se.matrix <- cbind(se.rpm.micro, se.rpm.arg.micro)
se.matrix <- cbind(se.rpm.micro, se.rpm.arg)


# Adjust margins: 4th value is right margin, increase to give space
par(mar = c(5, 4, 4, 10), xpd = TRUE)

matplot(Ramanshift, mean.matrix[, c(1, 2)], type = "l",  
        xlab = "Raman Shift (cm⁻¹)", ylab = "Normalized Intensity (a.u.)",  # <- removed y-axis label
        xlim = c(300, 1800), lwd = 2, col = c("#d95f02", "#1b9e77" ), lty = 1, 
        ylim = c(min(mean.matrix[, c(1, 2)] - se.matrix[, c(1, 2)]), 
                 max(mean.matrix[, c(1, 2)] + se.matrix[, c(1, 2)])),
        yaxt = "n")  # <- suppress y-axis ticks/labels


# Shaded SE regions
for (i in 1:2) {
  polygon(c(Ramanshift, rev(Ramanshift)),
          c(mean.matrix[, c(1, 2)][, i] + se.matrix[, i], 
            rev(mean.matrix[, c(1, 2)][, i] - se.matrix[, i])),
          col = adjustcolor(c("#d95f02", "#1b9e77" )[i], alpha.f = 0.3), 
          border = NA)
}

# Legend outside the plot but within the figure window
legend("topleft", inset = c(-0.01, 0),
       legend = c("- Arg", "+ Arg"),
       col = c("#d95f02", "#1b9e77" ), lty = 1, lwd = 2, bty = "n")

# Set custom x-axis ticks every 100 starting from 300 up to 2000
axis(1, at = seq(300, 1800, by = 100), labels = seq(300, 1800, by = 100))


# 2. Save what you just plotted
plot_saved <- recordPlot()

# 3. Replay inside a png() block
png("D:\\new raman\\raman data\\raman data\\20251028_TM7 for publication\\Arginine\\Raman_plot_final arginie_new.png", width = 3600, height = 1500, res = 300)
replayPlot(plot_saved)
dev.off()


# Select columns for the two groups
subset.dataset <- final.dataset[, c(51:100, 1:50)]

# Transpose so that each row is a sample
data.pca.micro <- t(subset.dataset)
data.pca.micro <- as.data.frame(data.pca.micro)

# Create group labels
group <- c(rep("rpm.micro", 50), rep("rpm.arg", 50))
data.pca.micro$group <- group

# Run PCA
final.dataset.pca.micro <- prcomp(data.pca.micro[, -ncol(data.pca.micro)], scale. = TRUE)

# Plot PCA
library(factoextra)
fviz_pca_ind(final.dataset.pca.micro,
             pointsize = 2,
             geom = "point",
             habillage = data.pca.micro$group,
             addEllipses = TRUE,
             ellipse.level = 0.95) +
  theme_minimal() +
  labs(title = "PCA: rpm.micro vs rpm.arg.micro")


# Load required libraries
library(ggplot2)
library(factoextra)
library(dplyr)

# Select columns for the two groups
subset.dataset <- final.dataset[, c(51:100, 1:50)]

# Transpose so each row is a sample
data.pca.micro <- t(subset.dataset)
data.pca.micro <- as.data.frame(data.pca.micro)

# Create group labels
group <- c(rep("+Arg", 50), rep("-Arg", 50))
data.pca.micro$group <- group

# Run PCA
final.dataset.pca.micro <- prcomp(data.pca.micro[, -ncol(data.pca.micro)], scale. = TRUE)

# Extract PCA data for plotting
pca_data <- as.data.frame(final.dataset.pca.micro$x)
pca_data$group <- data.pca.micro$group

# Percentage of variance explained
var_explained <- round(100 * final.dataset.pca.micro$sdev^2 / sum(final.dataset.pca.micro$sdev^2), 1)

# Plot PCA with ggplot2
ggplot(pca_data, aes(x = PC1, y = PC2, color = group, shape = group, fill = group)) +
  stat_ellipse(aes(fill = group), geom = "polygon", alpha = 0.2, level = 0.95, color = NA) +
  geom_point(size = 3) +
  scale_color_manual(values = c("#2ca25f", "#e6550d")) +
  scale_fill_manual(values = c("#2ca25f", "#e6550d")) +
  scale_shape_manual(values = c(21, 24)) +
  theme_minimal(base_size = 14) +
  theme(
    legend.title = element_blank(),
    legend.position = "right",
    panel.grid = element_blank(),
    axis.title = element_text(size = 14, face = "bold"),
    axis.text = element_text(size = 12)
  ) +
  labs(
    x = paste0("PC1 (", var_explained[1], "%)"),
    y = paste0("PC2 (", var_explained[2], "%)"),
    title = NULL
  )

# PCA plot with a full surrounding box

p <-ggplot(pca_data, aes(x = PC1, y = PC2, fill = group, shape = group)) +
  stat_ellipse(aes(fill = group), geom = "polygon", alpha = 0.2, color = NA, level = 0.95) +
  geom_point(aes(color = group), size = 1, stroke = 1.2) +
  scale_fill_manual(values = c("+Arg" = "#2ca25f", "-Arg" = "#e6550d")) +
  scale_color_manual(values = c("+Arg" = "#2ca25f", "-Arg" = "#e6550d")) +
  scale_shape_manual(values = c(21, 24)) +
  theme_minimal(base_size = 14) +
  theme(
    legend.title = element_blank(),
    legend.position = "right",
    panel.grid = element_blank(),
    axis.title = element_text(size = 14, face = "bold"),
    axis.text = element_text(size = 12),
    # ??? Add this line to draw the box border
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    # Optional: draw axis lines
    axis.line = element_line(colour = "black")
  ) +
  labs(
    x = paste0("PC1 (", var_explained[1], "%)"),
    y = paste0("PC2 (", var_explained[2], "%)")
  )
ggsave("PCA_publication_ready.png", plot = p, width = 6, height = 5, dpi = 1200)

### PERMANOVA 
install.packages("vegan")  # if not already installed
library(vegan)
# Transpose so each row is a sample (already done)
subset.dataset <- final.dataset[, c(51:100, 1:50)]
data.perm <- t(subset.dataset)

# Convert to data frame
data.perm <- as.data.frame(data.perm)

# Create a grouping factor
group <- factor(c(rep("+Arg", 50), rep("-Arg", 50)))

dist.mat <- dist(data.perm, method = "euclidean")

adonis.res <- adonis2(dist.mat ~ group, data = data.frame(group), permutations = 999)
adonis.res
# 'final.dataset.pca.micro' is your prcomp object
pca_loadings <- final.dataset.pca.micro$rotation  # loadings: columns = PCs, rows = Raman shifts
# 'final.dataset.pca.micro' is your prcomp object
pca_loadings <- final.dataset.pca.micro$rotation  # loadings: columns = PCs, rows = Raman shifts
# PC1 loadings
pc1_loadings <- pca_loadings[, "PC1"]
# Combine with Raman shift values
pc1_spectral_info <- data.frame(
  RamanShift = Ramanshift,
  PC1_loading = pc1_loadings
)
# Determine contribution
pc1_spectral_info$Contribution <- ifelse(pc1_spectral_info$PC1_loading < 0, "+Arg", "-Arg")

#install library
library(ggplot2)
library(dplyr)

# Prepare data
pc1_spectral_info <- data.frame(
  RamanShift = Ramanshift,
  PC1_loading = final.dataset.pca.micro$rotation[, "PC1"]
)

# Assign contribution based on sign
pc1_spectral_info <- pc1_spectral_info %>%
  mutate(Contribution = ifelse(PC1_loading < 0, "+Arg", "-Arg"),
         # Create a group to split line at sign change
         group = cumsum(c(1, diff(PC1_loading < 0) != 0))
  )

# Plot line with color changing at sign change
p_pc1 <- ggplot(pc1_spectral_info, aes(x = RamanShift, y = PC1_loading, color = Contribution, group = group)) +
  geom_line(size = 1.2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red", size = 1) +
  scale_color_manual(values = c("+Arg" = "#2ca25f", "-Arg" = "#e6550d")) +
  scale_x_continuous(breaks = seq(400, 1800, by = 200)) +
  labs(
    x = "Raman Shift (cm????)",
    y = "PC1 Loading",
    title = "Spectral Contribution to PC1"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.title = element_blank(),
    legend.position = "right",
    panel.grid = element_blank(),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(size = 12)
  )

# Save figure
ggsave("PC1_Loadings_Publication_Line_Color_Fixed.png", plot = p_pc1, width = 8, height = 5, dpi = 1200)
#quantification of the amount of phenylalanine 
rpm.micro.phe <- colSums(rpm.micro[402:414,]) #from wavenumber 770 cm-1 to 789 cm-1
rpm.arg.phe <- colSums(rpm.arg[402:414,])
#lp.Fn.galk.rna <- colSums(log.phase.Fn.galk[477:490,])
#lp.Fn.hmko.rna <- colSums(log.phase.Fn.hmko[477:490,])

# calculate the p-value from the above groups
t.test(rpm.micro.phe, rpm.arg.phe) # a p value (5.414e-08) smaller than 0.0001 was obtained

# Quantification of phenylalanine amount based on the integrated Raman intensity at 1003 cm-1
row1 <- rep(c(1), 50)
row2 <- rep(c(2), 50)
data <- data.frame (name = c(row1, row2), value = c(rpm.micro.phe, rpm.arg.phe)) #has to be data.frame format
data$name<- as.factor(data$name) 
library(ggplot2)
library(tidyverse)
library(hrbrthemes)
library(viridis)
ggplot(data, aes(x = name, y = value, fill = name)) +
  geom_boxplot(alpha = 0.80, size = 0.5) +
  geom_point(aes(colour = name), size = 5, shape = 21, position = position_jitterdodge()) +
  ylim(-5, 6)+ xlim(-2,3)+ylab("Integrated Raman Intensity")+
  theme(text = element_text(size = 24),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.x = element_blank(),
        axis.title.x = element_blank(), 
        legend.position = "none") + 
  scale_x_discrete(labels=c("-Arg", "+Arg"))+
  theme(axis.text.x = element_text(angle = 40, vjust = 1, hjust=1))+
  theme(panel.grid.major = element_blank(),panel.background = element_blank(), axis.line = element_line(colour = "black"))


#### ADS-project (+/- Glucose in Micro-oxic and Anoxic conditions)
# --- Load libraries ---
library(baseline)

# --- Function for standard error ---
se <- function(x) sd(x) / sqrt(length(x))

# --- Set working directory ---
setwd("D:\\new raman\\raman data\\raman data\\20251028_TM7 for publication\\Glucose")

# --- Read and combine all spectra ---
filelist <- list.files(pattern = ".*.txt")
datalist <- lapply(filelist, function(x) read.table(x, header = TRUE, sep = "\t"))
filelist <- as.data.frame(filelist)
combinedata <- do.call("cbind", datalist)

# --- Extract Raman shift and intensity ---
Ramanshift <- combinedata[, 1]
row_odd <- seq_len(ncol(combinedata)) %% 2
spectra <- combinedata[, row_odd == 0]
names(spectra) <- t(filelist)

# --- Baseline correction ---
spectra <- as.matrix(t(spectra))
spectra.bl <- baseline.modpolyfit(spectra, degree = 5, tol = 0.01, rep = 100)
spectra.corr <- t(spectra.bl[["corrected"]])
spectra.corr <- as.data.frame(spectra.corr)
names(spectra.corr) <- t(filelist)
spectra.corr <- t(spectra.corr)

# remove cosmic ray
library(hyperSpec.utils)
library(hyperSpec)
spectra.corr <- as.hyperSpec(spectra.corr)
spectra.corr.crr <- crr(spectra.corr, threshold = 20)

# plot the spectra after cosmic ray removal
spectra.corr.crr.data <- spectra.corr.crr@data$spc
matplot(Ramanshift, t(spectra.corr.crr.data), type = "l")

# --- Normalization ---
X <- t(spectra.corr.crr.data)
final.dataset <- scale(X, center = TRUE, scale = TRUE)
matplot(Ramanshift, final.dataset, type = "l")


# --- Select groups ---
rpm.micro <- final.dataset[, 51:100]        # -Glu
rpm.glu.micro <- final.dataset[, 151:199]   # +Glu

# --- Calculate mean and SE for each ---
mean.micro <- rowMeans(rpm.micro)
mean.glu <- rowMeans(rpm.glu.micro)
se.micro <- apply(rpm.micro, 1, se)
se.glu <- apply(rpm.glu.micro, 1, se)

# --- Add vertical offset (gap between groups) ---
offset <- 0
mean.glu.offset <- mean.glu + offset


# --- Plot ---

png("D:\\new raman\\raman data\\raman data\\20251028_TM7 for publication\\Glucose\\glu Micro_300-1800_New.png",
    width = 3600, height = 1500, res = 300)
par(mar = c(6, 2, 4, 2))  # reduce left margin since no y-axis text

plot(Ramanshift, mean.glu.offset, type = "l", lwd = 2.5, col = "#FF1493",
     xlim = c(300, 1800),
     ylim = c(min(mean.micro - se.micro), max(mean.glu.offset + se.glu)),
     xlab = "Raman shift (cm???¹)",
     ylab = "",          # remove y-axis label
     yaxt = "n",         # remove y-axis ticks and labels
     xaxt = "n",
     cex.lab = 1.8, cex.axis = 1.3, las = 1)

# --- Add custom x-axis ticks every 100 cm???? ---
axis(1, at = seq(300, 1800, by = 100), labels = seq(300, 1800, by = 100), cex.axis = 1.2)


# Shaded SE region for +Glu
polygon(c(Ramanshift, rev(Ramanshift)),
        c(mean.glu.offset + se.glu, rev(mean.glu.offset - se.glu)),
        col = adjustcolor("#FF1493", alpha.f = 0.3), border = NA)

# Add -Glu line
lines(Ramanshift, mean.micro, lwd = 2.5, col = "black")

# Shaded SE region for -Glu
polygon(c(Ramanshift, rev(Ramanshift)),
        c(mean.micro + se.micro, rev(mean.micro - se.micro)),
        col = adjustcolor("black", alpha.f = 0.3), border = NA)

# Add legend
legend("topleft",
       legend = c("- Glu M", "+ Glu M"),
       col = c("black", "#FF1493"),
       lty = 1, lwd = 2.5, bty = "n", cex = 1.3)

dev.off()

# --- Select groups ---
# --- Select groups (Anaerobic) ---
# --- Select groups (Anaerobic) ---
rpm.anaerobic <- final.dataset[, 1:50]        # -Glu Anaerobic
rpm.glu.anaerobic <- final.dataset[, 101:150]   # +Glu Anaerobic

# --- Calculate mean and SE for each ---
mean.ana <- rowMeans(rpm.anaerobic)
mean.glu.ana <- rowMeans(rpm.glu.anaerobic)
se.ana <- apply(rpm.anaerobic, 1, se)
se.glu.ana <- apply(rpm.glu.anaerobic, 1, se)

# --- Offset 0 ---
offset <- 0
mean.glu.ana.offset <- mean.glu.ana + offset

# --- Determine dynamic ylim to include all peaks ---
ymin <- min(c(mean.ana - se.ana, mean.glu.ana.offset - se.glu.ana))
ymax <- max(c(mean.ana + se.ana, mean.glu.ana.offset + se.glu.ana))

# --- Plot ---
png("D:\\new raman\\raman data\\raman data\\20251028_TM7 for publication\\Glucose\\glu_Ana 300-1800_New.png",
    width = 3600, height = 1500, res = 300)

par(mar = c(6, 2, 4, 2))  # reduce left margin

plot(Ramanshift, mean.glu.ana.offset, type = "l", lwd = 2.5, col = "#4B0082",
     xlim = c(300, 1800),
     ylim = c(ymin, ymax),
     xlab = "Raman shift (cm???¹)",
     ylab = "",  
     yaxt = "n",  # remove y-axis
     xaxt = "n",
     cex.lab = 1.8, cex.axis = 1.3, las = 1)

# --- X-axis ticks ---
axis(1, at = seq(300, 1800, by = 100), labels = seq(300, 1800, by = 100), cex.axis = 1.2)

# --- Shaded SE region for +Glu Anaerobic ---
polygon(c(Ramanshift, rev(Ramanshift)),
        c(mean.glu.ana.offset + se.glu.ana, rev(mean.glu.ana.offset - se.glu.ana)),
        col = adjustcolor("#4B0082", alpha.f = 0.3), border = NA)

# --- Add -Glu Anaerobic line ---
lines(Ramanshift, mean.ana, lwd = 2.5, col = "#008080")

# --- Shaded SE region for -Glu Anaerobic ---
polygon(c(Ramanshift, rev(Ramanshift)),
        c(mean.ana + se.ana, rev(mean.ana - se.ana)),
        col = adjustcolor("#008080", alpha.f = 0.3), border = NA)

# --- Legend ---
legend("topleft",
       legend = c("- Glu Ana", "+ Glu Ana"),
       col = c("#008080", "#4B0082"),
       lty = 1, lwd = 2.5, bty = "n", cex = 1.3)

dev.off()

# Combine the four groups into one dataset
subset.dataset <- final.dataset[, c(51:100, 1:50, 151:199, 101:150)]

# Create corresponding group labels (4 x 12 = 48)
group1 <- rep("rpm.micro", 50)
group2 <- rep("rpm.anaerobic", 50)
group3 <- rep("rpm.glu.micro", 49)
group4 <- rep("rpm.glu.anaerobic", 50)
group <- c(group1, group2, group3, group4)


# Prepare data for LDA
data.pca <- t(subset.dataset)
data.pca <- as.data.frame(data.pca)
data.pca$group <- factor(group)

library(MASS)
# Run LDA
data.lda <- lda(group ~ ., data = data.pca)

# Predict LDA values
data.lda.values <- predict(data.lda)
newdata <- data.frame(group = data.pca$group, data.lda.values$x)

# Calculate variance explained
lda_var <- data.lda$svd^2
lda_var_explained <- lda_var / sum(lda_var)
x_percent <- round(lda_var_explained[1] * 100, 2)
y_percent <- round(lda_var_explained[2] * 100, 2)

# Define custom colors
custom_colors <- c(
  "rpm.micro" = "black",
  "rpm.glu.micro" = "#FF1493",       # Hot pink
  "rpm.anaerobic" = "#008080",       # Teal
  "rpm.glu.anaerobic" = "#4B0082"    # Indigo
)
library(ggplot2)
# Plot
p <- ggplot(newdata, aes(x = LD1, y = LD2, color = group)) +
  geom_point(shape = 19, size = 1, alpha = 0.9) +
  stat_ellipse(geom = "polygon", aes(fill = group),
               alpha = 0.2, show.legend = FALSE, level = 0.95) +
  scale_color_manual(values = custom_colors) +
  scale_fill_manual(values = custom_colors) +
  xlab(paste0("LD1 (", x_percent, "%)")) +
  ylab(paste0("LD2 (", y_percent, "%)")) +
  theme_classic(base_size = 18) +
  theme(
    legend.title = element_blank(),
    panel.grid.major = element_line(color = "gray", linewidth = 0.3, linetype = 2),
    legend.position = "right"
  )
#ggsave("LDA analysis from four different states2.png", dpi = 1200)

ggsave("D:\\new raman\\raman data\\raman data\\20251028_TM7 for publication\\Glucose\\LDA_publication_ready.png", plot = p, width = 8, height = 5, dpi = 1200)

# --- Load vegan library for PERMANOVA ---
library(vegan)

# Prepare data for PERMANOVA
# Subset dataset: samples as rows, variables (Raman shift intensities) as columns
permanova.data <- t(subset.dataset)
permanova.data <- as.data.frame(permanova.data)
permanova.data$group <- factor(group)

lda_data <- data.frame(LD1 = newdata$LD1,
                       LD2 = newdata$LD2,
                       group = newdata$group)



pairwise.lda <- pairwise.adonis(
  x = lda_data[, c("LD1", "LD2")],
  factors = lda_data$group,
  perm = 999,
  sim.method = "euclidean",
  p.adjust.m = "BH"
)
print(pairwise.lda)

