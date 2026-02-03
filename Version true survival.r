library(tidyverse)
library(haven)
library(stringr)

root_dir <- "E:/课题任务/2025衰弱人群的LDL与心血管疾病的关系/Charls"

clean_charls_id <- function(x) {
  x <- str_trim(as.character(x))
  ifelse(nchar(x) == 11,
         paste0(substr(x,1,9), "0", substr(x,10,11)),
         x)
}

d11 <- read_dta(
  file.path(root_dir, "Final_Data/CHARLS_2011_Baseline_Full_Corrected.dta")
) %>%
  zap_formats() %>%
  rename_with(tolower) %>%
  rename(ID = id) %>%
  mutate(ID = clean_charls_id(ID)) %>%
  filter(cvd_11 == 0) %>%   # 剔除基线 CVD
  mutate(birth_year = 2011 - age_2011) %>%
  select(ID, birth_year)

df_13 <- read_dta(
  file.path(root_dir, "2013/Data/Health_Status_and_Functioning.dta")
) %>%
  zap_formats() %>%
  rename_with(tolower) %>%
  rename(ID = id) %>%
  mutate(ID = clean_charls_id(ID)) %>%
  filter(!is.na(ID)) %>%
  mutate(
    h_event = da007_w2_5,
    h_yr    = as.numeric(da007_w2_6_1),
    s_event = da019_w2_1,
    s_yr    = as.numeric(da019_w2_2_1),

    clean_h_yr = ifelse(h_event == 1 & h_yr >= 2011 & h_yr <= 2013, h_yr, NA),
    clean_s_yr = ifelse(s_event == 1 & s_yr >= 2011 & s_yr <= 2013, s_yr, NA),

    diag_year_13 = pmin(clean_h_yr, clean_s_yr, na.rm = TRUE)
  ) %>%
  select(ID, diag_year_13)

df_15 <- read_dta(
  file.path(root_dir, "2015/Data/Health_Status_and_Functioning.dta")
) %>%
  zap_formats() %>%
  rename_with(tolower) %>%
  rename(ID = id) %>%
  mutate(ID = clean_charls_id(ID)) %>%
  filter(!is.na(ID)) %>%
  mutate(
    h_yr = as.numeric(zda009_1_7_),
    s_yr = as.numeric(zda009_1_8_),

    h_yr = ifelse(h_yr >= 2011 & h_yr <= 2015, h_yr, NA),
    s_yr = ifelse(s_yr >= 2011 & s_yr <= 2015, s_yr, NA),

    diag_year_15 = pmin(h_yr, s_yr, na.rm = TRUE)
  ) %>%
  select(ID, diag_year_15)

df_18_cvd <- read_dta(
  file.path(root_dir, "2018/Data/Health_Status_and_Functioning.dta")
) %>%
  zap_formats() %>%
  rename_with(tolower) %>%
  rename(ID = id) %>%
  mutate(ID = clean_charls_id(ID)) %>%
  left_join(d11, by = "ID") %>%
  mutate(
    raw_h_yr = as.numeric(da009_1_7_),
    raw_h_ag = as.numeric(da009_2_7_),
    raw_s_yr = as.numeric(da009_1_8_),
    raw_s_ag = as.numeric(da009_2_8_),

    diag_h_year = ifelse(!is.na(raw_h_yr), raw_h_yr,
                         birth_year + raw_h_ag),
    diag_s_year = ifelse(!is.na(raw_s_yr), raw_s_yr,
                         birth_year + raw_s_ag),

    diag_year_18 = pmin(
      ifelse(diag_h_year >= 2011 & diag_h_year <= 2018, diag_h_year, NA),
      ifelse(diag_s_year >= 2011 & diag_s_year <= 2018, diag_s_year, NA),
      na.rm = TRUE
    )
  ) %>%
  select(ID, diag_year_18)

df_18_death <- read_dta(
  file.path(root_dir, "2018/Data/Sample_Infor.dta")
) %>%
  zap_formats() %>%
  rename_with(tolower) %>%
  rename(ID = id) %>%
  mutate(ID = clean_charls_id(ID)) %>%
  mutate(
    is_dead = ifelse(died == 1, 1, 0),
    iyear   = as.numeric(iyear),
    imonth  = as.numeric(imonth),
    death_time = ifelse(
      is_dead == 1,
      iyear + (imonth - 0.5) / 12,
      NA
    )
  ) %>%
  select(ID, is_dead, death_time)

t_start <- 2011.5
t_end   <- 2018.5

df_surv_final <- d11 %>%
  left_join(df_13, by = "ID") %>%
  left_join(df_15, by = "ID") %>%
  left_join(df_18_cvd, by = "ID") %>%
  left_join(df_18_death, by = "ID") %>%
  mutate(
    first_cvd_year = pmin(
      diag_year_13,
      diag_year_15,
      diag_year_18,
      na.rm = TRUE
    ),

    status_cr_final = case_when(
      !is.na(first_cvd_year) &
        (is.na(death_time) | first_cvd_year + 0.5 <= death_time) ~ 1,
      is.na(first_cvd_year) & !is.na(death_time) ~ 2,
      TRUE ~ 0
    ),

    t_event_final = case_when(
      status_cr_final == 1 ~ first_cvd_year + 0.5,
      status_cr_final == 2 ~ death_time,
      TRUE ~ t_end
    ),

    time_years_final = pmax(t_event_final - t_start, 0.01)
  )

message("====== 生存时间分布 ======")
summary(df_surv_final$time_years_final)

message("time ≤ 0.05 年比例：")
mean(df_surv_final$time_years_final <= 0.05, na.rm = TRUE)

hist(df_surv_final$time_years_final,
     breaks = 40,
     main = "Follow-up time distribution",
     xlab = "Years")

message("====== 竞争风险状态分布 ======")
table(df_surv_final$status_cr_final)
round(prop.table(table(df_surv_final$status_cr_final)) * 100, 2)

message("====== 首次 CVD 年份分布 ======")
table(df_surv_final$first_cvd_year, useNA = "ifany")

message("====== CVD vs Death 时间顺序核查 ======")
with(df_surv_final,
     table(status_cr_final,
           !is.na(first_cvd_year),
           !is.na(death_time)))


# ==============================================================================
# Step 11: 保存最终生存数据（已构建好 time + status）
# ==============================================================================

library(haven)

save_path_surv <- file.path(
  root_dir,
  "Final_Data/CHARLS_2011_2018_Survival_AllWaves_Final.dta"
)

if (!dir.exists(dirname(save_path_surv))) {
  dir.create(dirname(save_path_surv), recursive = TRUE)
}

write_dta(df_surv_final, save_path_surv)

message("✅ 最终生存数据已保存：")
message(save_path_surv)



















# ==============================================================================
# Step 12: 从硬盘重新读取数据（确保可复现）
# ==============================================================================

library(dplyr)
library(haven)
library(writexl)
library(stringr)

# ★ 根目录（与你之前保持一致）
root_dir <- "E:/课题任务/2025衰弱人群的LDL与心血管疾病的关系/Charls"

message("📂 正在从硬盘读取数据文件...")

# ------------------------------------------------------------------
# 1️⃣ 2011 基线数据
# ------------------------------------------------------------------
path_2011 <- file.path(
  root_dir,
  "Final_Data/CHARLS_2011_Baseline_Full_Corrected.dta"
)

df_2011 <- read_dta(path_2011) %>%
  zap_formats() %>%
  mutate(ID = as.character(ID))

# ------------------------------------------------------------------
# 2️⃣ 2015 随访数据
# ------------------------------------------------------------------
path_2015 <- file.path(
  root_dir,
  "Final_Data/CHARLS_2015_Wave3_Full.dta"
)

df_2015 <- read_dta(path_2015) %>%
  zap_formats() %>%
  mutate(ID = as.character(ID))

# ------------------------------------------------------------------
# 3️⃣ 生存分析数据（母表）
# ------------------------------------------------------------------
path_surv <- file.path(
  root_dir,
  "Final_Data/CHARLS_2011_2018_Survival_AllWaves_Final.dta"
)

df_surv_final <- read_dta(path_surv) %>%
  zap_formats() %>%
  mutate(ID = as.character(ID))

message("✅ 读取完成：")
message(paste("   - 2011 基线数据行数:", nrow(df_2011)))
message(paste("   - 2015 随访数据行数:", nrow(df_2015)))
message(paste("   - 生存数据行数:", nrow(df_surv_final)))


# ==============================================================================
# Step 13: 规范变量命名（避免 join 冲突，便于建模）
# ==============================================================================

# ---- 2011：所有非 ID 变量统一加 _2011 ----
df_2011_renamed <- df_2011 %>%
  rename_with(
    ~ paste0(., "_2011"),
    .cols = -c(ID,  contains("_2011")) # 排除 ID、age 和任何已经包含 _2011 的列
  )

df_2015_renamed <- df_2015 %>%
  rename_with(
    ~ paste0(., "_2015"),
    .cols = -c(ID, contains("_2015"))
  )


# ==============================================================================
# Step 14: 以生存数据为母表进行合并
# ==============================================================================

message("🔄 正在以生存数据为母表进行合并...")

df_merged <- df_surv_final %>%
  # 合并 2011 基线协变量
  left_join(df_2011_renamed, by = "ID") %>%
  # 合并 2015 随访协变量
  left_join(df_2015_renamed, by = "ID")

message("✅ 合并完成，合并后样本量：")
message(nrow(df_merged))


# ==============================================================================
# Step 15: 构建事件变量（用于不同模型）
# ==============================================================================

library(survival)

df_merged <- df_merged %>%
  mutate(
    # --------------------------------------------------
    # 1️⃣ CVD：cause-specific Cox
    #    status_cr_final == 1 视为事件
    #    死亡作为删失
    # --------------------------------------------------
    event_cvd_cs = ifelse(status_cr_final == 1, 1, 0),

    # --------------------------------------------------
    # 2️⃣ 全因死亡（严格定义）
    # --------------------------------------------------
    event_death_all = ifelse(status_cr_final == 2, 1, 0),

    # --------------------------------------------------
    # 3️⃣ 复合终点（CVD 或死亡，如需要）
    # --------------------------------------------------
    event_cvd_death_comp = ifelse(status_cr_final %in% c(1, 2), 1, 0)
  )


# ==============================================================================
# Step 16: 生存对象快速核查（推荐保留）
# ==============================================================================

message("====== 生存对象核查 ======")

summary(
  Surv(df_merged$time_years_final, df_merged$event_cvd_cs)
)

message("====== 全因死亡事件分布 ======")
print(table(df_merged$event_death_all))

message("====== 复合终点事件分布 ======")
print(table(df_merged$event_cvd_death_comp))


# ==============================================================================
# Step 17: 保存最终合并数据
# ==============================================================================

save_path_final <- file.path(
  root_dir,
  "Final_Data/CHARLS_2011_2015_2018_Merged_Final.xlsx"
)

if (!dir.exists(dirname(save_path_final))) {
  dir.create(dirname(save_path_final), recursive = TRUE)
}

write_xlsx(df_merged, save_path_final)

message("✅ 最终合并数据已保存：")
message(save_path_final)
message("🎉 全流程完成！")
