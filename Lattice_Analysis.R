# 0. فراخوانی پکیج‌های لازم
if (!require("agricolae")) install.packages("agricolae")
if (!require("openxlsx")) install.packages("openxlsx")
library(agricolae)
library(openxlsx)

# 1. خواندن داده‌ها (به لطف Rproj، مسیر به صورت خودکار تنظیم است)
lattice_data <- read.csv("Data.csv", stringsAsFactors = FALSE)

# تبدیل به فاکتور و اصلاح کدگذاری بلوک
lattice_data$Rep   <- as.factor(lattice_data$Rep)
lattice_data$Block <- as.factor(lattice_data$Block)
lattice_data$ENTRY <- as.factor(lattice_data$ENTRY)
lattice_data$Block_unique <- interaction(lattice_data$Rep, lattice_data$Block, drop = TRUE, sep = "_")

# لیست صفات
traits <- c("VGA", "DHE", "DMA", "PLH", "DTP", "TKW", 
            "Resistant", "YLD", "SiP", "NMB", "NSB", "HFP", "PIP", 
            "LTP", "LDG")

all_summary <- list()
all_lsd <- list()

cat("\nدر حال پردازش داده‌ها و آماده‌سازی فایل اکسل...\n")

for (trait in traits) {
  y_vec  <- suppressWarnings(as.numeric(lattice_data[[trait]]))
  keep   <- !is.na(y_vec)
  df_sub <- lattice_data[keep, ]
  y_sub  <- y_vec[keep]
  
  if(length(y_sub) == 0) next
  
  m_adj  <- lm(y_sub ~ df_sub$Rep + df_sub$Block_unique + df_sub$ENTRY)
  a_adj  <- anova(m_adj)
  
  v <- length(unique(df_sub$ENTRY))
  df_rep   <- a_adj["df_sub$Rep", "Df"]
  df_block <- a_adj["df_sub$Block_unique", "Df"]
  df_trt   <- a_adj["df_sub$ENTRY", "Df"]
  df_err   <- a_adj["Residuals", "Df"]
  
  ms_rep   <- a_adj["df_sub$Rep", "Mean Sq"]
  ms_block <- a_adj["df_sub$Block_unique", "Mean Sq"]
  ms_trt   <- a_adj["df_sub$ENTRY", "Mean Sq"]
  ms_err   <- a_adj["Residuals", "Mean Sq"]
  
  m_rcbd  <- lm(y_sub ~ df_sub$Rep + df_sub$ENTRY)
  ms_rcbd <- anova(m_rcbd)["Residuals", "Mean Sq"]
  loss <- ((v - 1) * (ms_rcbd - ms_err)) / ms_rcbd
  ms_eff <- if(is.na(loss) || loss <= 0) ms_err else ms_err * (v - 1) / (v - 1 + loss)
  RE <- ms_rcbd / ms_eff
  
  grand_mean <- mean(y_sub, na.rm = TRUE)
  cv_percent <- sqrt(ms_err) / grand_mean * 100
  
  res <- residuals(m_adj)
  sw_test <- shapiro.test(res)
  norm_status <- ifelse(sw_test$p.value > 0.05, "Normal", "Not Normal")
  
  summary_row <- data.frame(
    Trait = trait, Rep_df = df_rep, Block_df = df_block, Trt_df = df_trt, Error_df = df_err,
    Rep_MS = round(ms_rep, 2), Block_MS = round(ms_block, 2), Trt_MS = round(ms_trt, 2), Error_MS = round(ms_err, 2),
    Effective_Error_MS = round(ms_eff, 2), Efficiency_RE = round(RE, 2), Grand_Mean = round(grand_mean, 2), 
    CV_Percent = round(cv_percent, 2), Shapiro_p_value = round(sw_test$p.value, 4), Normality = norm_status
  )
  all_summary[[trait]] <- summary_row
  
  lsd_res <- LSD.test(m_adj, "df_sub$ENTRY", alpha = 0.05, p.adj = "none", console = FALSE)
  means_table <- lsd_res$groups
  colnames(means_table)[1] <- "Mean"
  means_table$Genotype <- rownames(means_table)
  means_table <- means_table[order(-means_table$Mean), ]
  
  lsd_df <- data.frame(
    Trait = trait, Genotype = means_table$Genotype, Mean = round(means_table$Mean, 2), LSD_Group = means_table$groups
  )
  all_lsd[[trait]] <- lsd_df
  cat(sprintf("✅ صفت %-10s پردازش شد.\n", trait))
}

final_summary_df <- do.call(rbind, all_summary)
final_lsd_df <- do.call(rbind, all_lsd)
rownames(final_summary_df) <- NULL
rownames(final_lsd_df) <- NULL

# اصلاح نهایی: حذف work_dir از مسیر فایل اکسل
excel_file <- "All_Traits_Results.xlsx"
wb <- createWorkbook()

addWorksheet(wb, "Summary_ANOVA_CV_Normality")
writeData(wb, sheet = "Summary_ANOVA_CV_Normality", final_summary_df)
headerStyle <- createStyle(textDecoration = "bold", fgFill = "#DDEBF7", halign = "center", border = "bottom")
addStyle(wb, sheet = "Summary_ANOVA_CV_Normality", style = headerStyle, rows = 1, cols = 1:ncol(final_summary_df), gridExpand = TRUE)

start_row_legend <- nrow(final_summary_df) + 4
legend_df <- data.frame(
  Abbreviation = c("Trait", "Rep_df", "Block_df", "Trt_df", "Error_df", "Rep_MS", "Block_MS", "Trt_MS", "Error_MS", "Effective_Error_MS", "Efficiency_RE", "Grand_Mean", "CV_Percent", "Shapiro_p_value", "Normality"),
  Description = c("نام صفت مورد بررسی", "درجه آزادی تکرار", "درجه آزادی بلوک داخل تکرار", "درجه آزادی تیمار", "درجه آزادی خطای داخل بلوک", "میانگین مربعات تکرار", "میانگین مربعات بلوک", "میانگین مربعات تیمار", "میانگین مربعات خطا", "میانگین مربعات خطای مؤثر", "کارآمدی نسبی (Efficiency)", "میانگین کل", "ضریب تغییرات (CV%)", "مقدار p نرمالیتی", "وضعیت نرمال بودن")
)
writeData(wb, sheet = "Summary_ANOVA_CV_Normality", x = legend_df, startRow = start_row_legend, startCol = 1)
legendHeaderStyle <- createStyle(textDecoration = "bold", fgFill = "#FFF2CC", border = "bottom")
addStyle(wb, sheet = "Summary_ANOVA_CV_Normality", style = legendHeaderStyle, rows = start_row_legend, cols = 1:2, gridExpand = TRUE)

addWorksheet(wb, "LSD_Means_All_Traits")
writeData(wb, sheet = "LSD_Means_All_Traits", final_lsd_df)
addStyle(wb, sheet = "LSD_Means_All_Traits", style = headerStyle, rows = 1, cols = 1:ncol(final_lsd_df), gridExpand = TRUE)

setColWidths(wb, sheet = "Summary_ANOVA_CV_Normality", cols = 1:ncol(final_summary_df), widths = "auto")
setColWidths(wb, sheet = "Summary_ANOVA_CV_Normality", cols = 1:2, widths = c(20, 60))
setColWidths(wb, sheet = "LSD_Means_All_Traits", cols = 1:ncol(final_lsd_df), widths = "auto")

saveWorkbook(wb, excel_file, overwrite = TRUE)

cat("\n🎉 تمام آنالیزها با موفقیت انجام و در فایل اکسل ذخیره شد:\n")
cat("📁", excel_file, "\n")

###################################
# فراخوانی پکیج‌های لازم
if (!require("agricolae")) install.packages("agricolae")
if (!require("openxlsx")) install.packages("openxlsx")
library(agricolae)
library(openxlsx)

cat("\nدر حال محاسبه میانگین‌های تصحیح‌شده و حروف LSD برای تمام صفات...\n")

# ایجاد یک دیتافریم خالی برای ذخیره میانگین‌ها و حروف
genotype_means <- data.frame(Genotype = sort(unique(lattice_data$ENTRY)))

for (trait in traits) {
  # 1. آماده‌سازی داده‌ها (حذف NA ها)
  y_vec  <- suppressWarnings(as.numeric(lattice_data[[trait]]))
  keep   <- !is.na(y_vec)
  
  # 2. ساخت دیتافریم تمیز برای این صفت
  temp_df <- data.frame(
    y      = y_vec[keep],
    Rep    = lattice_data$Rep[keep],
    Block  = lattice_data$Block_unique[keep],
    ENTRY  = lattice_data$ENTRY[keep]
  )
  
  # 3. ساخت مدل لاتیس
  m_adj  <- lm(y ~ Rep + Block + ENTRY, data = temp_df)
  
  # 4. اجرای آزمون LSD (سطح ۵ درصد)
  lsd_res <- LSD.test(m_adj, "ENTRY", alpha = 0.05, p.adj = "none", console = FALSE)
  means_table <- lsd_res$groups
  
  # 5. فرمت‌دهی حروف معنی‌داری (تبدیل abcd به a-d)
  formatted_letters <- sapply(means_table$groups, function(x) {
    # اگر طول رشته بیشتر از ۲ کاراکتر بود (مثلاً abc یا abcd)
    if (nchar(x) > 2) {
      paste0(substr(x, 1, 1), "-", substr(x, nchar(x), nchar(x)))
    } else {
      # اگر ۱ یا ۲ کاراکتر بود (مثل a یا ab) همونطور نگه دار
      x 
    }
  })
  
  # 6. ترکیب میانگین و حرف معنی‌داری فرمت‌شده (مثلاً "4.7 a-d")
  mean_with_letter <- paste0(round(means_table$y, 2), " ", formatted_letters)
  
  # 7. تطبیق ترتیب ژنوتیپ‌ها با جدول اصلی و اضافه کردن به دیتافریم
  genotype_means[[trait]] <- mean_with_letter[match(genotype_means$Genotype, rownames(means_table))]
}

# 8. ذخیره در فایل اکسل
wb_means <- createWorkbook()
addWorksheet(wb_means, "Genotypes_Means_LSD")
writeData(wb_means, sheet = "Genotypes_Means_LSD", genotype_means)

# راست‌چین کردن ستون‌ها و تنظیم عرض
center_style <- createStyle(halign = "center")
addStyle(wb_means, sheet = "Genotypes_Means_LSD", style = center_style, 
         rows = 1:(nrow(genotype_means) + 1), cols = 1:ncol(genotype_means), gridExpand = TRUE)
setColWidths(wb_means, sheet = "Genotypes_Means_LSD", cols = 1:ncol(genotype_means), widths = "auto")

saveWorkbook(wb_means, "Genotypes_Means_Matrix.xlsx", overwrite = TRUE)

cat("\n🎉 ماتریس میانگین‌ها همراه با حروف فرمت‌شده LSD در فایل 'Genotypes_Means_Matrix.xlsx' ذخیره شد.\n")
print(head(genotype_means, 5))
#####################
# 1. فراخوانی پکیج‌های لازم
if (!require("corrplot")) install.packages("corrplot")
library(corrplot)
library(agricolae) # برای استخراج میانگین‌ها

cat("\nدر حال محاسبه ماتریس همبستگی...\n")

# 2. استخراج میانگین‌های تصحیح‌شده (به صورت عددی) برای تمام صفات
numeric_means <- data.frame(Genotype = sort(unique(lattice_data$ENTRY)))

for (trait in traits) {
  y_vec  <- suppressWarnings(as.numeric(lattice_data[[trait]]))
  keep   <- !is.na(y_vec)
  
  temp_df <- data.frame(
    y      = y_vec[keep],
    Rep    = lattice_data$Rep[keep],
    Block  = lattice_data$Block_unique[keep],
    ENTRY  = lattice_data$ENTRY[keep]
  )
  
  m_adj  <- lm(y ~ Rep + Block + ENTRY, data = temp_df)
  lsd_res <- LSD.test(m_adj, "ENTRY", alpha = 0.05, p.adj = "none", console = FALSE)
  means_table <- lsd_res$groups
  
  # فقط ستون میانگین (y) را برمی‌داریم و در جدول ذخیره می‌کنیم
  numeric_means[[trait]] <- round(means_table$y[match(numeric_means$Genotype, rownames(means_table))], 2)
}

# 3. حذف ستون Genotype برای محاسبه همبستگی
cor_data <- numeric_means[, -1]

# 4. محاسبه ماتریس همبستگی پیرسون
cor_matrix <- cor(cor_data, use = "complete.obs", method = "pearson")

# 5. رسم و ذخیره هیت‌مپ در یک فایل PDF با کیفیت بالا
pdf("Correlation_Heatmap.pdf", width = 10, height = 9)

# تنظیم پارامترهای گرافیکی
par(xpd = TRUE) # اجازه چاپ متن در حاشیه‌ها

corrplot(cor_matrix, 
         method = "color",        # استفاده از رنگ برای نمایش مقدار همبستگی
         type = "upper",          # نمایش مثلث بالایی (برای جلوگیری از شلوغی)
         addCoef.col = "black",   # نمایش اعداد ضریب همبستگی درون مربع‌ها
         tl.col = "black",        # رنگ نام صفات (مشکی)
         tl.srt = 45,             # زاویه ۴۵ درجه نام صفات
         tl.cex = 0.9,            # اندازه فونت نام صفات
         number.cex = 0.7,        # اندازه فونت اعداد
         col = colorRampPalette(c("#BB4444", "#EE9988", "#FFFFFF", "#77AADD", "#4477AA"))(200),
         diag = FALSE,            # مخفی کردن قطر اصلی (که همیشه ۱ است)
         mar = c(0, 0, 2, 0),
         title = "Pearson Correlation Matrix of Agronomic Traits in Chickpea")

dev.off()

cat("\n🎉 هیت‌مپ همبستگی با موفقیت در فایل 'Correlation_Heatmap.pdf' ذخیره شد.\n")
########################
# فراخوانی پکیج‌ها
library(factoextra)
library(ggplot2)

cat("\nدر حال رسم نمودار پراکنش ژنوتیپ‌ها همراه با دایره همبستگی...\n")

# رسم نمودار ترکیبی با دایره
pdf("PCA_Genotypes_Trait_Contribution.pdf", width = 12, height = 10)

p3 <- fviz_pca_biplot(pca_res, 
                      # تنظیمات مربوط به صفات (فلش‌ها)
                      col.var = "contrib",              
                      gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
                      # تنظیمات مربوط به دایره همبستگی
                      circle = TRUE,               # 👈 این خط دایره را برمی‌گرداند
                      circle.color = "grey50",     # رنگ دایره (خاکستری)
                      circle.lty = "dashed",       # خط‌چین بودن دایره
                      # تنظیمات مربوط به ژنوتیپ‌ها (نقاط)
                      col.ind = "#4d4d4d",              
                      geom.ind = c("point", "text"),    
                      pointsize = 1.5,                  
                      labelsize = 3,                    
                      repel = TRUE,                     
                      # تنظیمات کلی
                      title = "Genotype Dispersion & Trait Contribution to PCs",
                      xlab = paste0("PC1 (", round(var_explained[1,2], 1), "%)"),
                      ylab = paste0("PC2 (", round(var_explained[2,2], 1), "%)"),
                      ggtheme = theme_bw())

print(p3)
dev.off()

cat("\n🎉 نمودار جدید همراه با دایره همبستگی در فایل 'PCA_Genotypes_Trait_Contribution.pdf' ذخیره شد.\n")


#############
# 1. نصب و فراخوانی پکیج‌های لازم
if (!require("metan")) install.packages("metan")
if (!require("dplyr")) install.packages("dplyr")
library(metan)
library(dplyr)
library(openxlsx)

cat("\nدر حال محاسبه مدل و شاخص MGIDI...\n")

# 2. آماده‌سازی داده‌ها (همانند قبل)
metan_data <- lattice_data %>%
  mutate(
    GEN = as.factor(ENTRY),
    ENV = "Gachsaran_2024",
    REP = as.factor(Rep)
  ) %>%
  select(GEN, ENV, REP, all_of(traits))

# 3. ساخت مدل خطی مختلط با تابع gamem
# 🔴 نکته کلیدی: استفاده از .data به جای data
model_gamem <- gamem(
  .data = metan_data, 
  gen = GEN, 
  rep = REP, 
  resp = all_of(traits),
  verbose = FALSE
)

# 4. تعیین ایده‌آل (Ideotype) با استفاده از "h" و "l"
ideotype_list <- c(
  VGA = "h", DHE = "l", DMA = "l", PLH = "h", DTP = "l",
  TKW = "h", Resistant = "h", YLD = "h", SiP = "h", NMB = "h",
  NSB = "h", HFP = "h", PIP = "h", LTP = "h", LDG = "h"
)

# 5. اجرای MGIDI با استفاده از مدل ساخته‌شده
mgidi_res <- mgidi(
  model_gamem, 
  ideotype = ideotype_list,
  SI = 15 # شدت انتخاب (مثلاً ۱۵ درصد ژنوتیپ‌های برتر)
)

# 6. نمایش نتایج
print(mgidi_res)

# 7. ذخیره رتبه‌بندی در اکسل
mgidi_table <- mgidi_res$MGIDI
write.xlsx(mgidi_table, "MGIDI_Rankings.xlsx")

# 8. رسم نمودار
pdf("MGIDI_Plot.pdf", width = 10, height = 8)
plot(mgidi_res, type = 1)
dev.off()

cat("\n🎉 محاسبات MGIDI انجام شد. فایل‌های MGIDI_Rankings.xlsx و MGIDI_Plot.pdf ذخیره شدند.\n")