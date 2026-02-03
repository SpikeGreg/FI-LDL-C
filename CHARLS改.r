# ==============================================================================
# 🏆 CHARLS 2011 基线数据全流程构建脚本 (终极修正版 V3.0)
#    针对课题：2025衰弱人群的LDL与心血管疾病的关系
#    核心修复：
#      1. FI计算：增加 Select 步骤，解决 ID 字符型报错
#      2. 体检数据：修正 SBP 变量名(qa003)，修复均值50的异常，清洗 999/993
#      3. 人口学：修正性别误用 (剔除 ba001 属相，使用 rgender)
#      4. 协变量：精准提取降脂药 (drug_lipid) 与 降压药 (drug_hibp)
# ==============================================================================

# --- 0. 环境设置 ---
if (!require("pacman")) install.packages("pacman")
pacman::p_load(tidyverse, haven, stringr)

# ★ 路径设置
root_dir <- "E:/课题任务/2025衰弱人群的LDL与心血管疾病的关系/Charls"

# --- 1. 定义工具函数 ---
clean_charls_id <- function(id_vec) {
  id_str <- str_trim(as.character(id_vec))
  id_str <- str_replace_all(id_str, "[^0-9]", "")
  len <- nchar(id_str)
  new_id <- ifelse(
    len == 12, id_str,
    ifelse(len == 11, paste0(substr(id_str, 1, 9), "0", substr(id_str, 10, 11)), NA_character_)
  )
  return(ifelse(!is.na(new_id) & str_detect(new_id, "^[0-9]{12}$"), new_id, NA_character_))
}

get_id_col <- function(df_names) {
  matches <- df_names[grep("^individualid$|^id$", df_names, ignore.case=TRUE)]
  if(length(matches) == 0) return(NA)
  return(matches[1])
}

find_col_name <- function(df_names, keywords) {
  df_names_lower <- tolower(df_names)
  for (key in keywords) {
    if (key %in% df_names_lower) return(df_names[which(df_names_lower == key)][1])
    match_idx <- grep(key, df_names_lower)
    if (length(match_idx) > 0) return(df_names[match_idx[which.min(nchar(df_names[match_idx]))]])
  }
  return(NA)
}

# ==============================================================================
# 模块 A: 提取 PSU (抽样设计)
# ==============================================================================
message("\nStep 1: 提取 PSU (CommunityID)...")
path_psu <- file.path(root_dir, "2011/Data/PSU.dta")

if(file.exists(path_psu)) {
  df_psu <- read_dta(path_psu) %>% zap_formats() %>% rename_with(tolower) %>%
    mutate(communityID = as.character(communityid)) %>%
    transmute(communityID, psu_id = communityID) %>%
    distinct(communityID, .keep_all = TRUE)
  message("   -> PSU 提取成功")
} else {
  warning("⚠️ 未找到 PSU.dta")
  df_psu <- data.frame(communityID = character())
}

# ==============================================================================
# 模块 B: 提取血检数据 (Blood_20140429.dta)
# ==============================================================================
message("Step 2: 提取血检数据...")
path_blood <- file.path(root_dir, "2011/Data/Blood_20140429.dta")

if(file.exists(path_blood)) {
  df_blood_raw <- read_dta(path_blood) %>% zap_formats()
  cols <- names(df_blood_raw)
  id_col <- get_id_col(cols)
  
  col_ldl   <- find_col_name(cols, c("newldl", "bl_ldl", "ldl"))
  col_wgt_bl <- find_col_name(cols, c("bloodweight", "blood_weight", "weight"))
  col_cho   <- find_col_name(cols, c("newcho", "bl_cho", "cho"))
  col_hdl   <- find_col_name(cols, c("newhdl", "bl_hdl", "hdl"))
  col_tg    <- find_col_name(cols, c("newtg",  "bl_tg",  "tg"))
  col_glu   <- find_col_name(cols, c("newglu", "bl_glu", "glu"))
  col_hba1c <- find_col_name(cols, c("newhba1c", "bl_hbalc", "hbalc"))
  col_crp   <- find_col_name(cols, c("newcrp", "bl_crp", "crp"))

  df_blood <- df_blood_raw %>%
    mutate(ID = clean_charls_id(get(id_col))) %>%
    filter(!is.na(ID))
  
  if(!is.na(col_ldl)) df_blood$ldl <- df_blood[[col_ldl]] else df_blood$ldl <- NA
  if(!is.na(col_cho)) df_blood$cho <- df_blood[[col_cho]] else df_blood$cho <- NA
  if(!is.na(col_hdl)) df_blood$hdl <- df_blood[[col_hdl]] else df_blood$hdl <- NA
  if(!is.na(col_tg))  df_blood$tg  <- df_blood[[col_tg]]  else df_blood$tg  <- NA
  if(!is.na(col_glu)) df_blood$glu <- df_blood[[col_glu]] else df_blood$glu <- NA
  if(!is.na(col_hba1c)) df_blood$hba1c <- df_blood[[col_hba1c]] else df_blood$hba1c <- NA
  if(!is.na(col_crp)) df_blood$crp <- df_blood[[col_crp]] else df_blood$crp <- NA

  df_blood$wgt_blood_raw <- if(!is.na(col_wgt_bl)) df_blood[[col_wgt_bl]] else 1
  df_blood <- df_blood %>% select(ID, ldl, cho, hdl, tg, glu, hba1c, crp, wgt_blood_raw)
  message("✅ 血检数据提取完成")
}

# ==============================================================================
# 模块 B2: 提取专项权重 (Weight.dta)
# ==============================================================================
message("Step 2.2: 提取专项权重文件...")
path_weight <- file.path(root_dir, "2011/Data/weight.dta")

if(file.exists(path_weight)) {
  df_weight_raw <- read_dta(path_weight) %>% zap_formats() %>% rename_with(tolower)
  df_weight <- df_weight_raw %>%
    mutate(ID = clean_charls_id(id)) %>%
    filter(!is.na(ID)) %>%
    select(ID, wgt_bio_adj = bio_weight2, wgt_ind_adj = ind_weight_ad2)
  message("✅ 专项权重提取成功")
} else {
  df_weight <- data.frame(ID = character())
}

# ==============================================================================
# 模块 C: 提取 FI (36项) & 药物变量 (2011 最终修复版)
#    - 核心修复：先 Select 后计算 FI，彻底杜绝 ID 类型报错
#    - 完整保留：d_heart, d_strok (用于纵向排除) 及 drug_hibp/lipid/diab
# ==============================================================================
message("Step 3: 提取健康状况、药物及FI...")
path_health <- file.path(root_dir, "2011/Data/health_status_and_functioning.dta")

# 读取数据
df_h_raw <- read_dta(path_health) %>% zap_formats() %>% rename_with(tolower)
id_h <- get_id_col(names(df_h_raw))

# --- 3.1 构建变量 ---
# 注意：这里我们先生成变量，稍后统一清理
df_health_temp <- df_h_raw %>%
  mutate(ID = clean_charls_id(get(id_h))) %>%
  filter(!is.na(ID)) %>%
  mutate(
    # [疾病确诊] 1=Yes, 其他=0
    d_hibp   = ifelse(da007_1_ == 1, 1, 0),
    d_dyslip = ifelse(da007_2_ == 1, 1, 0),
    d_diab   = ifelse(da007_3_ == 1, 1, 0),
    d_canc   = ifelse(da007_4_ == 1, 1, 0),
    d_lung   = ifelse(da007_5_ == 1, 1, 0),
    d_live   = ifelse(da007_6_ == 1, 1, 0),
    d_heart  = ifelse(da007_7_ == 1, 1, 0),
    d_strok  = ifelse(da007_8_ == 1, 1, 0),
    d_kidn   = ifelse(da007_9_ == 1, 1, 0), 
    d_stom   = ifelse(da007_10_ == 1, 1, 0), 
    d_psyc   = ifelse(da007_11_ == 1, 1, 0), 
    d_memo   = ifelse(da007_12_ == 1, 1, 0), 
    d_arth   = ifelse(da007_13_ == 1, 1, 0), 
    d_asth   = ifelse(da007_14_ == 1, 1, 0),

    # [药物使用]
    drug_hibp  = ifelse(d_hibp == 1 & da009_1_ == 1, 1, 0),
    drug_diab  = ifelse(d_diab == 1 & da009_3_ == 1, 1, 0),
    # 降脂药 (中药=1, 西药=2)
    drug_lipid = ifelse(d_dyslip == 1 & (
        (!is.na(da010_2_s1) & da010_2_s1 == 1) | 
        (!is.na(da010_2_s2) & da010_2_s2 == 2)
      ), 1, 0),

    # [FI组件]
    f_run=ifelse(db001>1&db001<9,1,0), f_walk=ifelse(db002>1&db002<9,1,0),
    f_100=ifelse(db003>1&db003<9,1,0), f_chair=ifelse(db004>1&db004<9,1,0),
    f_stair=ifelse(db005>1&db005<9,1,0), f_stoop=ifelse(db006>1&db006<9,1,0),
    f_arm=ifelse(db007>1&db007<9,1,0), f_lift=ifelse(db008>1&db008<9,1,0),
    f_coin=ifelse(db009>1&db009<9,1,0),
    a_drs=ifelse(db010>1&db010<9,1,0), a_bth=ifelse(db011>1&db011<9,1,0),
    a_eat=ifelse(db012>1&db012<9,1,0), a_bed=ifelse(db013>1&db013<9,1,0),
    a_tlt=ifelse(db014>1&db014<9,1,0), a_cnt=ifelse(db015>1&db015<9,1,0),
    i_hou=ifelse(db016>1&db016<9,1,0), i_cok=ifelse(db017>1&db017<9,1,0),
    i_shp=ifelse(db018>1&db018<9,1,0), i_phn=ifelse(db019>1&db019<9,1,0),
    i_med=ifelse(db020>1&db020<9,1,0),
    dep_l=ifelse(dc011>=3&dc011<9,1,0), dep_f=ifelse(dc014>=3&dc014<9,1,0),
    dep_s=ifelse(dc015>=3&dc015<9,1,0), dep_ln=ifelse(dc017>=3&dc017<9,1,0),
    srh = ifelse("da002" %in% names(df_h_raw) & da002>=4 & da002<9, 1, 0),
    
    # 协变量
    smoke = ifelse(da059 == 1, 1, 0), 
    drink = ifelse(da067 == 1, 1, 0),
    cvd_11 = ifelse(d_heart==1 | d_strok==1, 1, 0)
  ) %>%
  # ★★★ 关键修复：在这里先 Select，把原始垃圾变量全部扔掉！
  # 这样下一步 c_across(all_of(fi_cols)) 就绝对不会碰到 'id' 或 'da001' 了
  select(
    ID, 
    starts_with("d_"),    # 包含 d_heart, d_strok, d_hibp...
    starts_with("f_"),    # 功能
    starts_with("a_"),    # ADL
    starts_with("i_"),    # IADL
    starts_with("dep_"),  # 抑郁
    starts_with("drug_"), # 药物
    srh, smoke, drink, cvd_11
  )

# --- 3.2 计算 FI ---
# 定义不需要纳入 FI 计算的变量 (如 ID, 协变量, 结局变量, 药物变量)
# 注意：setdiff 是基于 names(df_health_temp) 的，因为上面已经 Select 过了，
# 所以这里不会再混入 'id' 或 'da001' 等原始垃圾变量，报错解除！
fi_exclude <- c("ID", "smoke", "drink", "cvd_11", 
                "d_heart", "d_strok", "d_dyslip", # 结局/分组变量通常不计入 FI
                "drug_lipid", "drug_hibp", "drug_diab")

fi_cols <- setdiff(names(df_health_temp), fi_exclude)

df_health_final <- df_health_temp %>%
  rowwise() %>%
  mutate(
    fi_2011 = mean(c_across(all_of(fi_cols)), na.rm = TRUE),
    valid_n = sum(!is.na(c_across(all_of(fi_cols))))
  ) %>%
  ungroup() %>%
  filter(valid_n >= 28) %>%
  # ★★★ 最终 Select：明确保留结局变量
  select(ID, fi_2011, smoke, drink, cvd_11, 
         d_heart, d_strok,          # <--- 必须保留
         d_dyslip, drug_lipid, 
         drug_hibp, drug_diab)

message("✅ 2011 健康数据提取成功 (报错已修复)")

# ==============================================================================
# 模块 D: 提取人口学与体检 (修复性别与血压)
# ==============================================================================
message("Step 4: 提取人口学与体检数据...")

# --- 4.1 人口学 (修复 Gender) ---
path_demo <- file.path(root_dir, "2011/Data/demographic_background.dta")
df_demo_raw <- read_dta(path_demo) %>% zap_formats() %>% rename_with(tolower)
id_d <- get_id_col(names(df_demo_raw))

df_demo <- df_demo_raw %>%
  mutate(ID = clean_charls_id(get(id_d)), communityID = as.character(communityid)) %>%
  filter(!is.na(ID)) %>%
  mutate(
    # ★ 修复：使用 rgender (ba001是属相)
    gender = case_when(
        "rgender" %in% names(.) & rgender == 1 ~ 1,
        "rgender" %in% names(.) & rgender == 2 ~ 0,
        TRUE ~ NA_real_ 
    ),
    birth_year = if("ba002_1" %in% names(.)) ba002_1 else NA,
    age_2011 = 2011 - birth_year,
    
    # 教育
    edu_raw = bd001,
    edu_level = case_when(
        edu_raw == 1 ~ 1,      # 文盲
        edu_raw %in% 2:3 ~ 2,  # 小学
        edu_raw == 4 ~ 3,      # 初中
        edu_raw %in% 5:7 ~ 4,  # 高中
        edu_raw >= 8 ~ 5,      # 大学及以上
        TRUE ~ NA_real_
    ),
    # 婚姻 (1=Married/Cohabiting, 0=Others)
    is_married = ifelse(be001 %in% c(1, 6), 1, 0)
  ) %>%
  select(ID, communityID, gender, age_2011, edu_level, is_married)

# --- 4.2 体检 (修复 SBP/BMI) ---
path_bio <- file.path(root_dir, "2011/Data/biomarkers.dta")

if(file.exists(path_bio)) {
  df_bio_raw <- read_dta(path_bio) %>% zap_formats() %>% rename_with(tolower)
  id_b <- get_id_col(names(df_bio_raw))
  
  df_bio <- df_bio_raw %>%
    mutate(ID = clean_charls_id(get(id_b))) %>% 
    filter(!is.na(ID)) %>%
    mutate(
        # ★ 修复变量名：从 qa003 开始 (qa002是时间)
        # ★ 修复数值：转 numeric 防止 factor 陷阱
        s1 = suppressWarnings(as.numeric(as.character(qa003))),
        s2 = suppressWarnings(as.numeric(as.character(qa007))),
        s3 = suppressWarnings(as.numeric(as.character(qa011))),
        
        d1 = suppressWarnings(as.numeric(as.character(qa004))),
        d2 = suppressWarnings(as.numeric(as.character(qa008))),
        d3 = suppressWarnings(as.numeric(as.character(qa012))),
        
        h_raw = suppressWarnings(as.numeric(as.character(qi002))),
        w_raw = suppressWarnings(as.numeric(as.character(ql002)))
    ) %>%
    mutate(
        # ★ 清洗：去除 993/999 及医学极值
        s1 = ifelse(s1 > 300 | s1 < 40 | s1 %in% c(993, 999), NA, s1),
        s2 = ifelse(s2 > 300 | s2 < 40 | s2 %in% c(993, 999), NA, s2),
        s3 = ifelse(s3 > 300 | s3 < 40 | s3 %in% c(993, 999), NA, s3),
        
        d1 = ifelse(d1 > 200 | d1 < 30 | d1 %in% c(993, 999), NA, d1),
        d2 = ifelse(d2 > 200 | d2 < 30 | d2 %in% c(993, 999), NA, d2),
        d3 = ifelse(d3 > 200 | d3 < 30 | d3 %in% c(993, 999), NA, d3),
        
        h_clean = ifelse(h_raw > 250 | h_raw < 50 | h_raw %in% c(993, 999), NA, h_raw),
        w_clean = ifelse(w_raw > 250 | w_raw < 20 | w_raw %in% c(993, 999, 0), NA, w_raw)
    ) %>%
    rowwise() %>%
    mutate(
        # 计算：优先后两次平均
        sbp = case_when(
           !is.na(s2) & !is.na(s3) ~ (s2 + s3) / 2,
           TRUE ~ mean(c(s1, s2, s3), na.rm = TRUE)
        ),
        dbp = case_when(
           !is.na(d2) & !is.na(d3) ~ (d2 + d3) / 2,
           TRUE ~ mean(c(d1, d2, d3), na.rm = TRUE)
        ),
        bmi = w_clean / ((h_clean/100)^2)
    ) %>%
    ungroup() %>%
    mutate(across(c(sbp, dbp, bmi), ~ifelse(is.nan(.), NA, .))) %>%
    select(ID, sbp, dbp, bmi)
    message("✅ 体检数据清洗完成 (已剔除异常值)")
} else { df_bio <- data.frame(ID=character()) }

# ==============================================================================
# 模块 E: 终极合并
# ==============================================================================
message("Step 5: 合并所有数据...")
df_final <- df_blood %>%
  inner_join(df_health_final, by="ID") %>%
  left_join(df_demo, by="ID") %>%
  left_join(df_bio, by="ID") %>%
  left_join(df_psu, by="communityID") %>%
  left_join(df_weight, by="ID")

save_path <- file.path(root_dir, "Final_Data/CHARLS_2011_Baseline_Full_Corrected.dta")
if(!dir.exists(dirname(save_path))) dir.create(dirname(save_path), recursive=TRUE)
write_dta(df_final, save_path)

# --- 最终质量报告 ---
message("\n==================================================")
message("📊 最终数据质量报告 (QC Report)")
message("==================================================")
message(paste("1. 最终样本量 (N):", nrow(df_final)))

# 检查 SBP 均值 (应在 130 左右)
sbp_mean <- round(mean(df_final$sbp, na.rm=TRUE), 1)
message(paste("2. 平均收缩压 (SBP):", sbp_mean, "mmHg", 
              ifelse(sbp_mean > 100 & sbp_mean < 150, "✅ (正常)", "❌ (异常!)")))

# 检查性别比例 (应在 48-50% 左右)
male_perc <- round(mean(df_final$gender, na.rm=TRUE)*100, 1)
message(paste("3. 男性比例:", male_perc, "%", 
              ifelse(male_perc > 45 & male_perc < 55, "✅ (正常)", "❌ (异常!)")))

# 检查降脂药服用人数
lipid_users <- sum(df_final$drug_lipid == 1, na.rm=TRUE)
message(paste("4. 服用降脂药人数:", lipid_users, 
              ifelse(lipid_users > 100, "✅ (正常)", "❌ (过少，请检查da007/da009!)")))

message("\n文件已保存至: ", save_path)
message("==================================================")


# ==============================================================================
# 🏆 CHARLS 2015 (Wave 3) 数据提取脚本 (终极修正版 V6.0)
#    - 修复：Module D 血压变量名 (qa002 -> qa003) [CRITICAL]
#    - 修复：Module D 增加 993/999 异常值清洗
#    - 扩展：自动提取 降压药(1)/降脂药(2)/降糖药(3)
#    - 兼容：ID 与 2011 完美对齐
# ==============================================================================

# --- 0. 环境设置 ---
if (!require("pacman")) install.packages("pacman")
pacman::p_load(tidyverse, haven, stringr)

root_dir <- "E:/课题任务/2025衰弱人群的LDL与心血管疾病的关系/Charls"

# --- 1. 工具函数 ---
clean_charls_id <- function(id_vec) {
  id_str <- str_trim(as.character(id_vec))
  id_str <- str_replace_all(id_str, "[^0-9]", "")
  len <- nchar(id_str)
  new_id <- ifelse(
    len == 12, id_str,
    ifelse(len == 11, paste0(substr(id_str, 1, 9), "0", substr(id_str, 10, 11)), NA_character_)
  )
  return(ifelse(!is.na(new_id) & str_detect(new_id, "^[0-9]{12}$"), new_id, NA_character_))
}

get_id_col <- function(df_names) {
  matches <- df_names[grep("^individualid$|^id$", df_names, ignore.case=TRUE)]
  if(length(matches) == 0) return(NA)
  return(matches[1])
}

# 2015 专用：提取疾病确诊 (兼容新老样本)
get_dis_15 <- function(df, idx) {
  # 1. 新样本确诊 (zda007_x_)
  v1 <- paste0("zda007_", idx, "_")
  # 2. 老样本确诊 (Verify: da007_w2_1_x_)
  v2 <- paste0("da007_w2_1_", idx, "_")
  # 3. 老样本医生告知 (Doctor: da007_w2_2_x_) - 可选，视严格程度而定，这里建议加上
  
  # 逻辑：只要有一个是1，就是确诊
  has_dis <- rep(0, nrow(df))
  
  if(v1 %in% names(df)) has_dis <- ifelse(!is.na(df[[v1]]) & df[[v1]]==1, 1, has_dis)
  if(v2 %in% names(df)) has_dis <- ifelse(!is.na(df[[v2]]) & df[[v2]]==1, 1, has_dis)
  
  return(has_dis)
}

# 2015 专用：提取药物治疗 (兼容新老样本)
# idx: 1=高血压, 2=血脂, 3=糖尿病
get_drug_15 <- function(df, idx) {
  # --- A. 新样本路径 (da010_x_s1=中药, s2=西药) ---
  # 注意：2015年西药的值是2，中药是1
  v_new_tcm  <- paste0("da010_", idx, "_s1")
  v_new_west <- paste0("da010_", idx, "_s2")
  
  drug_new <- rep(0, nrow(df))
  if(v_new_tcm %in% names(df))  drug_new <- ifelse(!is.na(df[[v_new_tcm]]) & df[[v_new_tcm]]==1, 1, drug_new)
  if(v_new_west %in% names(df)) drug_new <- ifelse(!is.na(df[[v_new_west]]) & df[[v_new_west]]==2, 1, drug_new)
  
  # --- B. 老样本路径 (da010_w2_x_y_) ---
  # 只要 da010_w2_{idx}_{any} 值为 1(Same) 或 3(New)，即为正在吃药
  # 构造正则匹配：da010_w2_1_.* (高血压), da010_w2_2_.* (血脂)
  pattern <- paste0("^da010_w2_", idx, "_")
  w2_cols <- grep(pattern, names(df), value = TRUE)
  
  drug_old <- rep(0, nrow(df))
  if(length(w2_cols) > 0) {
    # 行遍历检查
    drug_old <- apply(df[, w2_cols, drop=FALSE], 1, function(x) {
      if(any(x %in% c(1, 3), na.rm=TRUE)) return(1) else return(0)
    })
  }
  
  return(ifelse(drug_new == 1 | drug_old == 1, 1, 0))
}


# ==============================================================================
# 模块 A: 权重 (Weights)
# ==============================================================================
message("\nStep 1: 提取 2015 权重...")
path_wgt15 <- file.path(root_dir, "2015/Data/Weights.dta")
if(file.exists(path_wgt15)) {
  df_wgt15 <- read_dta(path_wgt15) %>% zap_formats() %>% rename_with(tolower) %>%
    mutate(ID = clean_charls_id(get(get_id_col(names(.))))) %>% filter(!is.na(ID)) %>%
    transmute(ID, wgt_bio_15 = biomarker_weight, wgt_ind_15 = indv_weight_ad2, psu_id_15 = communityid)
} else { stop("❌ 找不到 2015 Weights.dta") }

# ==============================================================================
# 模块 B: 血检 (Blood)
# ==============================================================================
message("Step 2: 提取 2015 血检 (LDL)...")
path_blood <- file.path(root_dir, "2015/Data/Blood.dta")
if(file.exists(path_blood)) {
  df_blood <- read_dta(path_blood) %>% zap_formats() %>%
    mutate(ID = clean_charls_id(get(get_id_col(names(.))))) %>% filter(!is.na(ID)) %>%
    mutate(ldl_15 = as.numeric(bl_ldl)) %>% select(ID, ldl_15) # 确认使用 bl_ldl
} else { df_blood <- data.frame(ID=character()) }

# ==============================================================================
# 模块 C: 提取 2015 健康与药物 (极简精准版)
# ==============================================================================
message("Step 3: 提取 2015 健康与药物 (仅保留西药/中药)...")
path_hlth <- file.path(root_dir, "2015/Data/Health_Status_and_Functioning.dta")

if(file.exists(path_hlth)) {
  df_h_raw <- read_dta(path_hlth) %>% zap_formats() %>% rename_with(tolower)
  
  # ★★★ 极简药物提取函数 ★★★
  # 目标：只提取确定的 [西药] 和 [中药]，剔除一切模糊项
  get_drug_15_strict <- function(df, idx) {
    # 1. 新样本 (New Sample): s1=中药, s2=西药
    v_new_1 <- paste0("da010_", idx, "_s1")
    v_new_2 <- paste0("da010_", idx, "_s2")
    
    is_drug_new <- rep(0, nrow(df))
    if(v_new_1 %in% names(df)) is_drug_new <- ifelse(!is.na(df[[v_new_1]]) & df[[v_new_1]]==1, 1, is_drug_new)
    if(v_new_2 %in% names(df)) is_drug_new <- ifelse(!is.na(df[[v_new_2]]) & df[[v_new_2]]==2, 1, is_drug_new)
    
    # 2. 老样本 (Old Sample): 锁定 _2_(西药) 和 _3_(中药)
    # 基于侦察结果：_1_, _5_, _9_, _10_, _13_, _14_ 均为非药物干扰项
    target_suffixes <- c(2, 3) 
    
    is_drug_old <- rep(0, nrow(df))
    for(i in target_suffixes) {
      col_name <- paste0("da010_w2_", idx, "_", i, "_")
      if(col_name %in% names(df)) {
        # 回答 1(Better)/2(Worse)/3(Same) 均视为正在服药
        is_drug_old <- ifelse(!is.na(df[[col_name]]) & df[[col_name]] %in% c(1, 2, 3), 1, is_drug_old)
      }
    }
    
    return(ifelse(is_drug_new == 1 | is_drug_old == 1, 1, 0))
  }

  df_health_15 <- df_h_raw %>%
    mutate(ID = clean_charls_id(get(get_id_col(names(.))))) %>%
    filter(!is.na(ID)) %>%
    mutate(
      # [1] 疾病确诊 (保持不变)
      d_hibp_15   = get_dis_15(., 1),
      d_dyslip_15 = get_dis_15(., 2),
      d_diab_15   = get_dis_15(., 3),
      d_heart_15  = get_dis_15(., 7),
      d_strok_15  = get_dis_15(., 8),
      
      # [2] 药物提取 (使用极简函数)
      drug_hibp_15  = ifelse(d_hibp_15 == 1 & get_drug_15_strict(., 1) == 1, 1, 0),
      drug_lipid_15 = ifelse(d_dyslip_15 == 1 & get_drug_15_strict(., 2) == 1, 1, 0),
      drug_diab_15  = ifelse(d_diab_15 == 1 & get_drug_15_strict(., 3) == 1, 1, 0),
      
      # [3] FI 组件 (保持不变)
      d_canc=get_dis_15(.,4), d_lung=get_dis_15(.,5), d_live=get_dis_15(.,6),
      d_kidn=get_dis_15(.,9), d_stom=get_dis_15(.,10), d_psyc=get_dis_15(.,11),
      d_memo=get_dis_15(.,12), d_arth=get_dis_15(.,13), d_asth=get_dis_15(.,14),
      
      f_run = ifelse(db001 %in% 2:4, 1, 0), f_walk = ifelse(db002 %in% 2:4, 1, 0),
      f_100 = ifelse(db003 %in% 2:4, 1, 0), f_chair= ifelse(db004 %in% 2:4, 1, 0),
      f_stair=ifelse(db005 %in% 2:4, 1, 0), f_stoop= ifelse(db006 %in% 2:4, 1, 0),
      f_arm = ifelse(db007 %in% 2:4, 1, 0), f_lift = ifelse(db008 %in% 2:4, 1, 0),
      f_coin= ifelse(db009 %in% 2:4, 1, 0),
      a_drs = ifelse(db010 %in% 2:4, 1, 0), a_bth = ifelse(db011 %in% 2:4, 1, 0),
      a_eat = ifelse(db012 %in% 2:4, 1, 0), a_bed = ifelse(db013 %in% 2:4, 1, 0),
      a_tlt = ifelse(db014 %in% 2:4, 1, 0), a_cnt = ifelse(db015 %in% 2:4, 1, 0),
      i_hou = ifelse(db016 %in% 2:4, 1, 0), i_cok = ifelse(db017 %in% 2:4, 1, 0),
      i_shp = ifelse(db018 %in% 2:4, 1, 0), i_phn = ifelse(db019 %in% 2:4, 1, 0),
      i_med = ifelse(db020 %in% 2:4, 1, 0),
      dep_l = ifelse(dc011 %in% 3:4, 1, 0), dep_f = ifelse(dc014 %in% 3:4, 1, 0),
      dep_s = ifelse(dc015 %in% 3:4, 1, 0), dep_ln= ifelse(dc017 %in% 3:4, 1, 0),
      srh   = ifelse(da002 %in% 4:5, 1, 0)
    )

  # 计算 FI
  fi_vars <- c("d_hibp_15", "d_diab_15", "d_canc", "d_lung", "d_live", "d_kidn", "d_stom", "d_psyc", "d_memo", "d_arth", "d_asth",
               "f_run", "f_walk", "f_100", "f_chair", "f_stair", "f_stoop", "f_arm", "f_lift", "f_coin",
               "a_drs", "a_bth", "a_eat", "a_bed", "a_tlt", "a_cnt", "i_hou", "i_cok", "i_shp", "i_phn", "i_med",
               "dep_l", "dep_f", "dep_s", "dep_ln", "srh")
               
  df_fi_15 <- df_health_15 %>%
    rowwise() %>%
    mutate(
        fi_2015 = mean(c_across(all_of(fi_vars)), na.rm = TRUE),
        fi_n_15 = sum(!is.na(c_across(all_of(fi_vars))))
    ) %>%
    ungroup() %>%
    filter(fi_n_15 >= 28) %>%
    select(ID, fi_2015, d_heart_15, d_strok_15, d_dyslip_15, 
           drug_hibp_15, drug_lipid_15, drug_diab_15)

} else { df_fi_15 <- data.frame(ID=character()) }

# ==============================================================================
# 模块 C: 提取 2015 健康与药物 (Fix for 99% CVD Error)
#    - 核心修正：剔除 verify 变量，只使用 zda007 (新样本) 和 da007 (老样本新发)
#    - 结果预期：发病率回归正常 (约 10%-15%)
# ==============================================================================
message("Step 3: 提取 2015 健康与药物 (修复疾病定义)...")
path_hlth <- file.path(root_dir, "2015/Data/Health_Status_and_Functioning.dta")

if(file.exists(path_hlth)) {
  df_h_raw <- read_dta(path_hlth) %>% zap_formats() %>% rename_with(tolower)
  
  # ★★★ 修复后的疾病提取函数 ★★★
  # 逻辑：只提取明确的 [新样本确诊] 和 [老样本新确诊]
  get_dis_fix <- function(df, idx) {
    # 1. 新样本确诊 (zda007_x_)
    v_new <- paste0("zda007_", idx, "_")
    # 2. 老样本新确诊 (da007_x_)
    v_old <- paste0("da007_", idx, "_")
    # 3. 补充：老样本 Verification 中明确说 "不准确"(2) 的情况可能暗示状态改变，
    #    但为保险起见，我们只取明确的 v_old 和 v_new。
    
    res <- rep(0, nrow(df))
    if(v_new %in% names(df)) res <- ifelse(!is.na(df[[v_new]]) & df[[v_new]] == 1, 1, res)
    if(v_old %in% names(df)) res <- ifelse(!is.na(df[[v_old]]) & df[[v_old]] == 1, 1, res)
    
    return(res)
  }

  # ★★★ 药物提取函数 (保持之前的精准逻辑) ★★★
  get_drug_fix <- function(df, idx) {
    # 新样本
    v_new_1 <- paste0("da010_", idx, "_s1"); v_new_2 <- paste0("da010_", idx, "_s2")
    is_drug <- rep(0, nrow(df))
    if(v_new_1 %in% names(df)) is_drug <- ifelse(!is.na(df[[v_new_1]]) & df[[v_new_1]]==1, 1, is_drug)
    if(v_new_2 %in% names(df)) is_drug <- ifelse(!is.na(df[[v_new_2]]) & df[[v_new_2]]==2, 1, is_drug)
    
    # 老样本 (只锁定 _2_ 西药, _3_ 中药)
    for(i in c(2, 3)) {
      col <- paste0("da010_w2_", idx, "_", i, "_")
      if(col %in% names(df)) is_drug <- ifelse(!is.na(df[[col]]) & df[[col]] %in% c(1,2,3), 1, is_drug)
    }
    return(is_drug)
  }

  df_health_15 <- df_h_raw %>%
    mutate(ID = clean_charls_id(get(get_id_col(names(.))))) %>%
    filter(!is.na(ID)) %>%
    mutate(
      # [1] 疾病确诊 (使用新函数)
      d_hibp_15   = get_dis_fix(., 1),
      d_dyslip_15 = get_dis_fix(., 2),
      d_diab_15   = get_dis_fix(., 3),
      d_heart_15  = get_dis_fix(., 7),
      d_strok_15  = get_dis_fix(., 8),
      
      # [2] 药物提取
      drug_hibp_15  = ifelse(d_hibp_15 == 1 & get_drug_fix(., 1) == 1, 1, 0),
      drug_lipid_15 = ifelse(d_dyslip_15 == 1 & get_drug_fix(., 2) == 1, 1, 0),
      drug_diab_15  = ifelse(d_diab_15 == 1 & get_drug_fix(., 3) == 1, 1, 0),
      
      # [3] FI 组件
      d_canc=get_dis_fix(.,4), d_lung=get_dis_fix(.,5), d_live=get_dis_fix(.,6),
      d_kidn=get_dis_fix(.,9), d_stom=get_dis_fix(.,10), d_psyc=get_dis_fix(.,11),
      d_memo=get_dis_fix(.,12), d_arth=get_dis_fix(.,13), d_asth=get_dis_fix(.,14),
      
      f_run = ifelse(db001 %in% 2:4, 1, 0), f_walk = ifelse(db002 %in% 2:4, 1, 0),
      f_100 = ifelse(db003 %in% 2:4, 1, 0), f_chair= ifelse(db004 %in% 2:4, 1, 0),
      f_stair=ifelse(db005 %in% 2:4, 1, 0), f_stoop= ifelse(db006 %in% 2:4, 1, 0),
      f_arm = ifelse(db007 %in% 2:4, 1, 0), f_lift = ifelse(db008 %in% 2:4, 1, 0),
      f_coin= ifelse(db009 %in% 2:4, 1, 0),
      a_drs = ifelse(db010 %in% 2:4, 1, 0), a_bth = ifelse(db011 %in% 2:4, 1, 0),
      a_eat = ifelse(db012 %in% 2:4, 1, 0), a_bed = ifelse(db013 %in% 2:4, 1, 0),
      a_tlt = ifelse(db014 %in% 2:4, 1, 0), a_cnt = ifelse(db015 %in% 2:4, 1, 0),
      i_hou = ifelse(db016 %in% 2:4, 1, 0), i_cok = ifelse(db017 %in% 2:4, 1, 0),
      i_shp = ifelse(db018 %in% 2:4, 1, 0), i_phn = ifelse(db019 %in% 2:4, 1, 0),
      i_med = ifelse(db020 %in% 2:4, 1, 0),
      dep_l = ifelse(dc011 %in% 3:4, 1, 0), dep_f = ifelse(dc014 %in% 3:4, 1, 0),
      dep_s = ifelse(dc015 %in% 3:4, 1, 0), dep_ln= ifelse(dc017 %in% 3:4, 1, 0),
      srh   = ifelse(da002 %in% 4:5, 1, 0)
    )

  # 计算 FI
  fi_vars <- c("d_hibp_15", "d_diab_15", "d_canc", "d_lung", "d_live", "d_kidn", "d_stom", "d_psyc", "d_memo", "d_arth", "d_asth",
               "f_run", "f_walk", "f_100", "f_chair", "f_stair", "f_stoop", "f_arm", "f_lift", "f_coin",
               "a_drs", "a_bth", "a_eat", "a_bed", "a_tlt", "a_cnt", "i_hou", "i_cok", "i_shp", "i_phn", "i_med",
               "dep_l", "dep_f", "dep_s", "dep_ln", "srh")
               
  df_fi_15 <- df_health_15 %>%
    rowwise() %>%
    mutate(
        fi_2015 = mean(c_across(all_of(fi_vars)), na.rm = TRUE),
        fi_n_15 = sum(!is.na(c_across(all_of(fi_vars))))
    ) %>%
    ungroup() %>%
    filter(fi_n_15 >= 28) %>%
    select(ID, fi_2015, d_heart_15, d_strok_15, d_dyslip_15, 
           drug_hibp_15, drug_lipid_15, drug_diab_15)

  message("✅ 2015 健康数据修复完成 (已包含正确的心脏病/中风变量)")
  
} else { stop("❌ 找不到 2015 Health 文件") }

# ==============================================================================
# 模块 D: 2015 人口与体检 (修复 SBP + 993清洗)
# ==============================================================================
message("Step 4: 提取 2015 体检...")

path_demo <- file.path(root_dir, "2015/Data/Demographic_Background.dta")
if(file.exists(path_demo)) {
  df_demo <- read_dta(path_demo) %>% zap_formats() %>% rename_with(tolower) %>%
    mutate(ID = clean_charls_id(get(get_id_col(names(.))))) %>% filter(!is.na(ID)) %>%
    transmute(ID, age_2015 = 2015 - ba002_1)
} else { df_demo <- data.frame(ID=character()) }

path_bio <- file.path(root_dir, "2015/Data/Biomarker.dta")
if(file.exists(path_bio)) {
  df_bio <- read_dta(path_bio) %>% zap_formats() %>% rename_with(tolower) %>%
    mutate(ID = clean_charls_id(get(get_id_col(names(.))))) %>% filter(!is.na(ID)) %>%
    mutate(
      # ★ 修复 1: 变量名 (qa003 是血压!)
      s1 = suppressWarnings(as.numeric(as.character(qa003))),
      s2 = suppressWarnings(as.numeric(as.character(qa007))),
      s3 = suppressWarnings(as.numeric(as.character(qa011))),
      d1 = suppressWarnings(as.numeric(as.character(qa004))),
      d2 = suppressWarnings(as.numeric(as.character(qa008))),
      d3 = suppressWarnings(as.numeric(as.character(qa012))),
      h_raw = suppressWarnings(as.numeric(as.character(qi002))),
      w_raw = suppressWarnings(as.numeric(as.character(ql002)))
    ) %>%
    mutate(
      # ★ 修复 2: 993/999 清洗 (2015 特有 993)
      s1 = ifelse(s1 > 300 | s1 < 40 | s1 %in% c(993, 999), NA, s1),
      s2 = ifelse(s2 > 300 | s2 < 40 | s2 %in% c(993, 999), NA, s2),
      s3 = ifelse(s3 > 300 | s3 < 40 | s3 %in% c(993, 999), NA, s3),
      d1 = ifelse(d1 > 200 | d1 < 30 | d1 %in% c(993, 999), NA, d1),
      d2 = ifelse(d2 > 200 | d2 < 30 | d2 %in% c(993, 999), NA, d2),
      d3 = ifelse(d3 > 200 | d3 < 30 | d3 %in% c(993, 999), NA, d3),
      h_clean = ifelse(h_raw > 250 | h_raw < 50 | h_raw %in% c(993, 999), NA, h_raw),
      w_clean = ifelse(w_raw > 250 | w_raw < 20 | w_raw %in% c(993, 999), NA, w_raw)
    ) %>%
    rowwise() %>%
    mutate(
      sbp_15 = case_when(!is.na(s2) & !is.na(s3) ~ (s2 + s3) / 2, TRUE ~ mean(c(s1, s2, s3), na.rm = TRUE)),
      dbp_15 = case_when(!is.na(d2) & !is.na(d3) ~ (d2 + d3) / 2, TRUE ~ mean(c(d1, d2, d3), na.rm = TRUE)),
      bmi_15 = w_clean / ((h_clean/100)^2)
    ) %>%
    ungroup() %>%
    mutate(across(c(sbp_15, dbp_15, bmi_15), ~ifelse(is.nan(.), NA, .))) %>%
    select(ID, sbp_15, dbp_15, bmi_15)
} else { df_bio <- data.frame(ID=character()) }

# ==============================================================================
# 模块 E: 合并
# ==============================================================================
message("Step 5: 合并 2015...")
df_2015_final <- df_wgt15 %>%
  left_join(df_blood, by="ID") %>%
  left_join(df_fi_15, by="ID") %>%
  left_join(df_bio, by="ID") %>%
  left_join(df_demo, by="ID")

save_path <- file.path(root_dir, "Final_Data/CHARLS_2015_Wave3_Full.dta")
if(!dir.exists(dirname(save_path))) dir.create(dirname(save_path), recursive=TRUE)
write_dta(df_2015_final, save_path)

# --- 最终检查 ---
message("\n================ QC Report (2015) ================")
message(paste("样本量:", nrow(df_2015_final)))
message(paste("SBP均值:", round(mean(df_2015_final$sbp_15, na.rm=T), 1), " (预期 ~130)"))
message(paste("LDL均值:", round(mean(df_2015_final$ldl_15, na.rm=T), 1)))
message(paste("降脂药(n):", sum(df_2015_final$drug_lipid_15==1, na.rm=T)))
message("==================================================")






# ==============================================================================
# 🏆 模块 F (Final): 生存分析数据构建 (CHARLS 2011–2015)
#    - Incident CVD
#    - Competing risk: non-CVD death
#    - Time-to-event with conservative timing
# ==============================================================================

if (!require("pacman")) install.packages("pacman")
pacman::p_load(tidyverse, haven, stringr)

root_dir <- "E:/课题任务/2025衰弱人群的LDL与心血管疾病的关系/Charls"

# ------------------------------------------------------------------------------
# 工具函数：ID 统一清洗
# ------------------------------------------------------------------------------
clean_charls_id <- function(x) {
  x <- str_trim(as.character(x))
  ifelse(nchar(x) == 11,
         paste0(substr(x, 1, 9), "0", substr(x, 10, 11)),
         x)
}

# ------------------------------------------------------------------------------
# 1. 读取基线与随访数据（统一 ID）
# ------------------------------------------------------------------------------
message("📥 读取基线与随访数据...")

d11 <- read_dta(file.path(root_dir,
                          "Final_Data/CHARLS_2011_Baseline_Full_Corrected.dta")) %>%
  mutate(ID = clean_charls_id(ID))

d15 <- read_dta(file.path(root_dir,
                          "Final_Data/CHARLS_2015_Wave3_Full.dta")) %>%
  mutate(ID = clean_charls_id(ID))

# ------------------------------------------------------------------------------
# 2. 提取 2015 原始发病年份 (zda009)
# ------------------------------------------------------------------------------
message("📅 提取确诊年份...")

path_h15_raw <- file.path(root_dir,
                          "2015/Data/Health_Status_and_Functioning.dta")

df_diag_time <- read_dta(path_h15_raw) %>%
  zap_formats() %>%
  rename_with(tolower) %>%
  mutate(ID = clean_charls_id(get(
    grep("^id$", names(.), ignore.case = TRUE, value = TRUE)[1]
  ))) %>%
  filter(!is.na(ID)) %>%
  mutate(
    h_yr = if ("zda009_1_7_" %in% names(.)) as.numeric(zda009_1_7_) else NA,
    s_yr = if ("zda009_1_8_" %in% names(.)) as.numeric(zda009_1_8_) else NA,

    h_yr = ifelse(h_yr < 2011 | h_yr > 2015, NA, h_yr),
    s_yr = ifelse(s_yr < 2011 | s_yr > 2015, NA, s_yr),

    diag_year = pmin(h_yr, s_yr, na.rm = TRUE)
  ) %>%
  select(ID, diag_year)

# ------------------------------------------------------------------------------
# 3. 提取死亡信息（不强行构造死亡时间）
# ------------------------------------------------------------------------------
message("☠️ 提取死亡信息...")

path_s15 <- file.path(root_dir,
                      "2015/Data/Sample_Infor.dta")

df_death <- read_dta(path_s15) %>%
  zap_formats() %>%
  rename_with(tolower) %>%
  mutate(ID = clean_charls_id(get(
    grep("^id$", names(.), ignore.case = TRUE, value = TRUE)[1]
  ))) %>%
  filter(!is.na(ID)) %>%
  mutate(
    is_dead = ifelse(!is.na(died) & died == 1, 1, 0)
  ) %>%
  select(ID, is_dead)

# ------------------------------------------------------------------------------
# 4. 构建生存数据集
# ------------------------------------------------------------------------------
message("🧬 合并并计算生存时间...")

t_start <- 2011.5
t_end   <- 2015.5

df_surv <- d11 %>%
  left_join(d15, by = "ID") %>%
  left_join(df_diag_time, by = "ID") %>%
  left_join(df_death, by = "ID") %>%
  filter(cvd_11 == 0) %>%   # 剔除基线已患 CVD
  mutate(
    # -------------------------
    # A. 结局状态
    # -------------------------
    new_cvd = ifelse(
      (!is.na(d_heart_15) & d_heart_15 == 1) |
      (!is.na(d_strok_15) & d_strok_15 == 1),
      1, 0
    ),

    status_cr = case_when(
      new_cvd == 1 ~ 1,                 # CVD 事件
      new_cvd == 0 & is_dead == 1 ~ 2,   # 非 CVD 死亡（竞争风险）
      TRUE ~ 0                          # 删失
    ),

    # -------------------------
    # B. 时间点
    # -------------------------
    t_event = case_when(
      status_cr == 1 & !is.na(diag_year) ~ diag_year + 0.5,
      TRUE ~ t_end
    ),

    time_years = pmax(t_event - t_start, 0.01),

    # -------------------------
    # C. 变化指标
    # -------------------------
    delta_ldl = ldl_15 - ldl,
    delta_fi  = fi_2015 - fi_2011
  )

# ------------------------------------------------------------------------------
# 5. 保存
# ------------------------------------------------------------------------------
save_path <- file.path(root_dir,
                       "Final_Data/CHARLS_2011_2015_Survival.dta")
write_dta(df_surv, save_path)

message("✅ 生存分析数据集已保存：")
message(save_path)




message("========== Step 7.1 样本与结局分布 ==========")

n_total <- nrow(df_surv)

table_status <- table(df_surv$status_cr)
prop_status  <- round(prop.table(table_status) * 100, 2)

print(table_status)
print(prop_status)


message("========== Step 7.2 随访时间 ==========")

summary(df_surv$time_years)

# 是否大量集中在最小值
mean(df_surv$time_years <= 0.05)


message("========== Step 7.3 诊断年份一致性 ==========")

with(df_surv,
     table(status_cr,
           is.na(diag_year)))


message("========== Step 7.4 基线暴露分布 ==========")

df_surv %>%
    group_by(status_cr) %>%
    summarise(
        n = n(),
        ldl_mean = mean(ldl, na.rm = TRUE),
        fi_mean  = mean(fi_2011, na.rm = TRUE),
        age_mean = mean(age_2011, na.rm = TRUE),
        age_sd   = sd(age_2011, na.rm = TRUE)
    )



message("========== Step 7.5 暴露变化 ==========")

summary(df_surv$delta_ldl)
summary(df_surv$delta_fi)
          

