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