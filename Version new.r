library(dplyr)
library(table1)
library(Hmisc)

df_tab1 <- df_merged %>%
  mutate(
    Group = factor(event_cvd_cs,
                   levels = c(0, 1),
                   labels = c("No Incident CVD", "Incident CVD")),

    Gender  = factor(gender_2011, levels = c(0, 1),
                     labels = c("Female", "Male")),
    Smoking = factor(smoke_2011, levels = c(0, 1),
                     labels = c("Non-Smoker", "Smoker")),
    Drinking = factor(drink_2011, levels = c(0, 1),
                      labels = c("Non-Drinker", "Drinker")),
    Lipid_Lowering_Drug = factor(drug_lipid_2011, levels = c(0, 1),
                                 labels = c("No", "Yes")),
    BP_Lowering_Drug = factor(drug_hibp_2011, levels = c(0, 1),
                              labels = c("No", "Yes")),
    Diabetes_Drug = factor(drug_diab_2011, levels = c(0, 1),
                           labels = c("No", "Yes")),

    Age   = age_2011,
    LDL_C = ldl_2011,
    FI    = fi_2011
  )

label(df_tab1$Age) <- "Age (years)"
label(df_tab1$LDL_C) <- "LDL-C (mg/dL)"
label(df_tab1$FI) <- "Frailty Index"

table1(
  ~ Age + LDL_C + FI +
    Gender + Smoking + Drinking +
    Lipid_Lowering_Drug + BP_Lowering_Drug + Diabetes_Drug | Group,
  data = df_tab1,
  overall = "Total",
  render.continuous = c(. = "Mean (SD)")
)



#1️⃣ 尺度转换（不变）
library(dplyr)
library(survival)
library(broom)
library(purrr)

df_merged <- df_merged %>%
  mutate(
    ldl_10 = ldl_2011 / 10,
    fi_01  = fi_2011 / 0.1,
    age_10 = age_2011 / 10
  )

#2️⃣ 变量集合（不变）
vars_uni_scaled <- c(
  "ldl_10",
  "fi_01",
  "age_10",
  "gender_2011",
  "edu_level_2011",
  "is_married_2011",
  "smoke_2011",
  "drink_2011",
  "drug_lipid_2011",
  "drug_hibp_2011",
  "drug_diab_2011"
)

#3️⃣ 加权单因素 Cox（CVD）
run_uni_cox_w <- function(var, data) {
  fml <- as.formula(
    paste0("Surv(time_years_final, event_cvd_cs) ~ ", var)
  )

  fit <- coxph(
    fml,
    data    = data,
    weights = wgt_ind_adj_2011,
    robust  = TRUE,
    cluster = psu_id_2011
  )

  tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
    mutate(variable = var)
}

uni_cvd_results_w <- map_dfr(
  vars_uni_scaled,
  run_uni_cox_w,
  data = df_merged
)


#4️⃣ 加权多因素 Cox（CVD）
fml_multi <- as.formula(
  paste0(
    "Surv(time_years_final, event_cvd_cs) ~ ",
    paste(vars_uni_scaled, collapse = " + ")
  )
)

multi_cvd_results_w <- coxph(
  fml_multi,
  data    = df_merged,
  weights = wgt_ind_adj_2011,
  robust  = TRUE,
  cluster = psu_id_2011
) %>%
  tidy(exponentiate = TRUE, conf.int = TRUE)


#5️⃣ 分层变量构建（不变）
df_merged <- df_merged %>%
  mutate(
    FI_group = cut(
      fi_2011,
      breaks = quantile(fi_2011, probs = c(0, 1/3, 2/3, 1), na.rm = TRUE),
      labels = c("Low FI", "Medium FI", "High FI"),
      include.lowest = TRUE
    ),
    LDL_group = cut(
      ldl_2011,
      breaks = quantile(ldl_2011, probs = c(0, 1/3, 2/3, 1), na.rm = TRUE),
      labels = c("Low LDL", "Medium LDL", "High LDL"),
      include.lowest = TRUE
    )
  )

#6️⃣ LDL-C 分层 FI 的加权 Cox
cox_ldl_by_fi_w <- df_merged %>%
  filter(!is.na(FI_group)) %>%
  group_by(FI_group) %>%
  group_modify(~ {
    fit <- coxph(
      Surv(time_years_final, event_cvd_cs) ~
        ldl_10 + age_10 + gender_2011 + edu_level_2011 +
        is_married_2011 + smoke_2011 + drink_2011 +
        drug_lipid_2011 + drug_hibp_2011 + drug_diab_2011,
      data    = .x,
      weights = wgt_ind_adj_2011,
      robust  = TRUE,
      cluster = psu_id_2011
    )
    tidy(fit, exponentiate = TRUE, conf.int = TRUE)
  }) %>%
  ungroup() %>%
  filter(term == "ldl_10") %>%
  mutate(
    Variable = "LDL-C (per 10 mg/dL)",
    HR = round(estimate, 2),
    `95% CI` = paste0(round(conf.low, 2), "–", round(conf.high, 2)),
    `p-value` = ifelse(p.value < 0.001, "<0.001",
                       formatC(p.value, format = "f", digits = 3))
  ) %>%
  select(FI_group, Variable, HR, `95% CI`, `p-value`)

#7️⃣ FI 分层 LDL-C 的加权 Cox
cox_fi_by_ldl_w <- df_merged %>%
  filter(!is.na(LDL_group)) %>%
  group_by(LDL_group) %>%
  group_modify(~ {
    fit <- coxph(
      Surv(time_years_final, event_cvd_cs) ~
        fi_01 + age_10 + gender_2011 + edu_level_2011 +
        is_married_2011 + smoke_2011 + drink_2011 +
        drug_lipid_2011 + drug_hibp_2011 + drug_diab_2011,
      data    = .x,
      weights = wgt_ind_adj_2011,
      robust  = TRUE,
      cluster = psu_id_2011
    )
    tidy(fit, exponentiate = TRUE, conf.int = TRUE)
  }) %>%
  ungroup() %>%
  filter(term == "fi_01") %>%
  mutate(
    Variable = "Frailty Index (per 0.1)",
    HR = round(estimate, 2),
    `95% CI` = paste0(round(conf.low, 2), "–", round(conf.high, 2)),
    `p-value` = ifelse(p.value < 0.001, "<0.001",
                       formatC(p.value, format = "f", digits = 3))
  ) %>%
  select(LDL_group, Variable, HR, `95% CI`, `p-value`)

#8️⃣ 加权交互效应模型
cox_interaction_w <- coxph(
  Surv(time_years_final, event_cvd_cs) ~
    ldl_10 * fi_01 +
    age_10 + gender_2011 + edu_level_2011 +
    is_married_2011 + smoke_2011 + drink_2011 +
    drug_lipid_2011 + drug_hibp_2011 + drug_diab_2011,
  data    = df_merged,
  weights = wgt_ind_adj_2011,
  robust  = TRUE,
  cluster = psu_id_2011
)

interaction_summary <- tidy(
  cox_interaction_w,
  exponentiate = TRUE,
  conf.int = TRUE
)

#9️⃣ 统一输出
list(
  uni_cvd_results_w   = uni_cvd_results_w,
  multi_cvd_results_w = multi_cvd_results_w,
  cox_ldl_by_fi_w     = cox_ldl_by_fi_w,
  cox_fi_by_ldl_w     = cox_fi_by_ldl_w,
  interaction_summary = interaction_summary
)




#Step 0️⃣ 必要准备
# ================================================================
# 0. 环境与变量准备
# ================================================================
library(survival)
library(rms)
library(dplyr)
library(ggplot2)

# ---- 尺度统一 ----
df_merged <- df_merged %>%
  mutate(
    ldl_10 = ldl_2011 / 10,
    age_10 = age_2011 / 10
  )

# ---- FI 三分位 ----
df_merged <- df_merged %>%
  mutate(
    fi_tertile = cut(
      fi_2011,
      breaks = quantile(fi_2011, probs = c(0, 1/3, 2/3, 1), na.rm = TRUE),
      include.lowest = TRUE,
      labels = c("Low FI", "Medium FI", "High FI")
    )
  )

# ---- LDL-C 三分位（用于分类交互）----
df_merged <- df_merged %>%
  mutate(
    LDL_tertile = cut(
      ldl_2011,
      breaks = quantile(ldl_2011, probs = c(0, 1/3, 2/3, 1), na.rm = TRUE),
      include.lowest = TRUE,
      labels = c("Low LDL", "Medium LDL", "High LDL")
    )
  )

# ---- datadist（rms 必须）----
dd <- datadist(df_merged)
options(datadist = "dd")

#Step 1️⃣ 线性 Cox（基准模型，对照用）
cox_linear <- cph(
  Surv(time_years_final, event_cvd_cs) ~
    ldl_10 +
    fi_tertile +
    age_10 + gender_2011 + edu_level_2011 + is_married_2011 +
    smoke_2011 + drink_2011 +
    drug_lipid_2011 + drug_hibp_2011 + drug_diab_2011,
  data = df_merged,
  weights = wgt_ind_adj_2011,
  x = TRUE,
  y = TRUE
)

summary(cox_linear)

#Step 2️⃣ 检验 LDL-C 是否存在非线性（RCS 的前置依据）
cox_rcs_main <- cph(
  Surv(time_years_final, event_cvd_cs) ~
    rcs(ldl_10, 4) +
    fi_tertile +
    age_10 + gender_2011 + edu_level_2011 + is_married_2011 +
    smoke_2011 + drink_2011 +
    drug_lipid_2011 + drug_hibp_2011 + drug_diab_2011,
  data = df_merged,
  weights = wgt_ind_adj_2011,
  x = TRUE,
  y = TRUE
)

anova(cox_rcs_main)

#Step 3️⃣ 分类 LDL-C × FI 的交互（解释性验证）
cox_ldl_cat <- cph(
  Surv(time_years_final, event_cvd_cs) ~
    LDL_tertile * fi_tertile +
    age_10 + gender_2011 + edu_level_2011 + is_married_2011 +
    smoke_2011 + drink_2011 +
    drug_lipid_2011 + drug_hibp_2011 + drug_diab_2011,
  data = df_merged,
  weights = wgt_ind_adj_2011,
  x = TRUE,
  y = TRUE
)

anova(cox_ldl_cat)

#Step 4️⃣ 核心模型：RCS × Frailty 交互
cox_ldl_fi_rcs <- cph(
  Surv(time_years_final, event_cvd_cs) ~
    rcs(ldl_10, 4) * fi_tertile +
    age_10 + gender_2011 + edu_level_2011 + is_married_2011 +
    smoke_2011 + drink_2011 +
    drug_lipid_2011 + drug_hibp_2011 + drug_diab_2011,
  data = df_merged,
  weights = wgt_ind_adj_2011,
  x = TRUE,
  y = TRUE
)

anova(cox_ldl_fi_rcs)

#Step 5️⃣ 比例风险假设（不能省）
cox.zph(cox_ldl_fi_rcs)


#Step 6️⃣ RCS 预测与绘图（最终展示）
plot_ldl_fi <- Predict(
  cox_ldl_fi_rcs,
  ldl_10,
  fi_tertile,
  ref.zero = TRUE,
  fun = exp
)

ggplot(
  plot_ldl_fi,
  aes(
    x = ldl_10,
    y = yhat,
    color = fi_tertile,
    fill  = fi_tertile
  )
) +
  geom_line(linewidth = 1.2) +
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    alpha = 0.2,
    color = NA
  ) +
  scale_color_brewer(palette = "Set1") +
  scale_fill_brewer(palette = "Set1") +
  labs(
    x = "LDL-C (per 10 mg/dL)",
    y = "Hazard Ratio for CVD",
    color = "Frailty tertile",
    fill  = "Frailty tertile"
  ) +
  theme_minimal(base_size = 14)











#Δ的引入
library(dplyr)
# =========================================================
# 1. 重命名 2015 变量（只做一次）
# =========================================================
df_merged <- df_merged %>%
  rename(
    ldl_2015 = ldl_15_2015,
    bmi_2015 = bmi_15_2015
  )

# =========================================================
# 2. 构建 Δ 指标 + 重标化
# =========================================================
df_merged <- df_merged %>%
  mutate(
    # ---- raw change ----
    delta_fi  = fi_2015  - fi_2011,
    delta_ldl = ldl_2015 - ldl_2011,

    # ---- rescaled ----
    fi_01        = fi_2011 / 0.1,
    delta_fi_01  = delta_fi / 0.1,
    ldl_10       = ldl_2011 / 10,
    delta_ldl_10 = delta_ldl / 10,
    age_10       = age_2011 / 10
  )

#2.1 ΔFI 的独立效应（控制 baseline FI）
library(survival)
library(broom)

cox_delta_fi <- coxph(
  Surv(time_years_final, event_cvd_cs) ~
    fi_01 +                 # baseline FI
    delta_fi_01 +           # ΔFI
    ldl_10 +                # baseline LDL
    age_10 + gender_2011 +
    edu_level_2011 + is_married_2011 +
    smoke_2011 + drink_2011 +
    drug_lipid_2011 +
    drug_hibp_2011 +
    drug_diab_2011,
  data    = df_merged,
  weights = wgt_ind_adj_2011,
  robust  = TRUE
)

tidy(cox_delta_fi, exponentiate = TRUE, conf.int = TRUE)

#2.2 ΔLDL 的独立效应（控制 baseline LDL）
cox_delta_ldl <- coxph(
  Surv(time_years_final, event_cvd_cs) ~
    ldl_10 +                # baseline LDL
    delta_ldl_10 +          # ΔLDL
    fi_01 +                 # baseline FI
    age_10 + gender_2011 +
    edu_level_2011 + is_married_2011 +
    smoke_2011 + drink_2011 +
    drug_lipid_2011 +
    drug_hibp_2011 +
    drug_diab_2011,
  data    = df_merged,
  weights = wgt_ind_adj_2011,
  robust  = TRUE
)

tidy(cox_delta_ldl, exponentiate = TRUE, conf.int = TRUE)

#3.1 不同 ΔFI 状态下：baseline LDL → CVD
df_merged <- df_merged %>%
  mutate(
    delta_fi_group = factor(
      case_when(
        delta_fi <= -0.03 ~ "Improved",
        delta_fi >=  0.03 ~ "Worsened",
        TRUE              ~ "Stable"
      ),
      levels = c("Improved", "Stable", "Worsened")
    )
  )

cox_ldl_by_delta_fi <- df_merged %>%
  group_by(delta_fi_group) %>%
  group_modify(~ {

    if (nrow(.x) < 100) return(NULL)

    fit <- coxph(
      Surv(time_years_final, event_cvd_cs) ~
        ldl_10 +
        age_10 + gender_2011 +
        smoke_2011 + drink_2011 +
        drug_lipid_2011 +
        drug_hibp_2011 +
        drug_diab_2011,
      data    = .x,
      weights = .x$wgt_ind_adj_2011,
      robust  = TRUE
    )

    tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
      filter(term == "ldl_10")
  }) %>%
  ungroup()

#3.2 不同 ΔLDL 状态下：baseline FI → CVD
df_merged <- df_merged %>%
  mutate(
    delta_ldl_group = factor(
      case_when(
        delta_ldl <= -10 ~ "Decreased",
        delta_ldl >=  10 ~ "Increased",
        TRUE             ~ "Stable"
      ),
      levels = c("Decreased", "Stable", "Increased")
    )
  )

cox_fi_by_delta_ldl <- df_merged %>%
  group_by(delta_ldl_group) %>%
  group_modify(~ {

    if (nrow(.x) < 100) return(NULL)

    fit <- coxph(
      Surv(time_years_final, event_cvd_cs) ~
        fi_01 +
        age_10 + gender_2011 +
        smoke_2011 + drink_2011 +
        drug_lipid_2011 +
        drug_hibp_2011 +
        drug_diab_2011,
      data    = .x,
      weights = .x$wgt_ind_adj_2011,
      robust  = TRUE
    )

    tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
      filter(term == "fi_01")
  }) %>%
  ungroup()


# Δ分组
df_merged <- df_merged %>%
  mutate(
    delta_fi_group = factor(
      case_when(
        delta_fi <= -0.03 ~ "Improved",
        delta_fi >=  0.03 ~ "Worsened",
        TRUE              ~ "Stable"
      ),
      levels = c("Improved", "Stable", "Worsened")
    ),
    delta_ldl_group = factor(
      case_when(
        delta_ldl <= -10 ~ "Decreased",
        delta_ldl >=  10 ~ "Increased",
        TRUE             ~ "Stable"
      ),
      levels = c("Decreased", "Stable", "Increased")
    )
  )

# =========================================================
# 2. 联合分组：基线 + Δ
# =========================================================
df_merged <- df_merged %>%
  mutate(
    # ---- FI 联合分组 ----
    fi_2011_group = case_when(
      fi_2011 < quantile(fi_2011, 1/3, na.rm = TRUE) ~ "Low",
      fi_2011 < quantile(fi_2011, 2/3, na.rm = TRUE) ~ "Medium",
      TRUE ~ "High"
    ),
    fi_2011_group = factor(fi_2011_group, levels = c("Low","Medium","High")),
    fi_comb_group = factor(paste(fi_2011_group, delta_fi_group, sep = "_")),

    # ---- LDL 联合分组 ----
    ldl_2011_group = case_when(
      ldl_2011 < quantile(ldl_2011, 1/3, na.rm = TRUE) ~ "Low",
      ldl_2011 < quantile(ldl_2011, 2/3, na.rm = TRUE) ~ "Medium",
      TRUE ~ "High"
    ),
    ldl_2011_group = factor(ldl_2011_group, levels = c("Low","Medium","High")),
    ldl_comb_group = factor(paste(ldl_2011_group, delta_ldl_group, sep = "_"))
  ) %>%
  # 再次标准化基础变量
  mutate(
    fi_01        = fi_2011 / 0.1,
    delta_fi_01  = delta_fi / 0.1,
    ldl_10       = ldl_2011 / 10,
    delta_ldl_10 = delta_ldl / 10,
    age_10       = age_2011 / 10
  )

# =========================================================
# 3. 分组 Cox 模型分析
# =========================================================
library(purrr)
library(survival)
library(broom)

# ---- FI_comb_group 对 LDL 的效应 ----
fi_comb_ldl_multi <- map_dfr(
  split(df_merged, df_merged$fi_comb_group),
  function(df_sub) {
    if (nrow(df_sub) < 50) return(NULL)
    fit <- coxph(
      Surv(time_years_final, event_cvd_cs) ~
        ldl_10 +
        age_10 + gender_2011 +
        edu_level_2011 + is_married_2011 +
        smoke_2011 + drink_2011 +
        drug_lipid_2011 + drug_hibp_2011 + drug_diab_2011,
      data    = df_sub,
      weights = df_sub$wgt_ind_adj_2011,
      robust  = TRUE
    )
    tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
      filter(term == "ldl_10") %>%
      mutate(
        fi_comb_group = unique(df_sub$fi_comb_group),
        Variable = "LDL-C (per 10 mg/dL)"
      )
  }
)

# ---- LDL_comb_group 对 FI 的效应 ----
ldl_comb_fi_multi <- map_dfr(
  split(df_merged, df_merged$ldl_comb_group),
  function(df_sub) {
    if (nrow(df_sub) < 50) return(NULL)
    fit <- coxph(
      Surv(time_years_final, event_cvd_cs) ~
        fi_01 +
        age_10 + gender_2011 +
        edu_level_2011 + is_married_2011 +
        smoke_2011 + drink_2011 +
        drug_lipid_2011 + drug_hibp_2011 + drug_diab_2011,
      data    = df_sub,
      weights = df_sub$wgt_ind_adj_2011,
      robust  = TRUE
    )
    tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
      filter(term == "fi_01") %>%
      mutate(
        ldl_comb_group = unique(df_sub$ldl_comb_group),
        Variable = "Frailty Index (per 0.1)"
      )
  }
)

# =========================================================
# 4. 结果整理（可直接用于表格/绘图）
# =========================================================
# 组合成一张表
combined_results <- bind_rows(
  fi_comb_ldl_multi %>% rename(Group = fi_comb_group),
  ldl_comb_fi_multi %>% rename(Group = ldl_comb_group)
) %>%
  select(Variable, Group, estimate, conf.low, conf.high, p.value)

# 查看结果
print(combined_results)







df_merged %>%
  group_by(fi_comb_group) %>%
  summarise(
    n = n(),
    events = sum(event_cvd_cs == 1)
  )


library(dplyr)
library(rms)
library(ggplot2)
library(purrr)
library(patchwork)
library(broom)

# ------------------------------
# 定义绘图函数
# ------------------------------
plot_rcs_by_group_gg <- function(data, group_name) {
  
  dat_sub <- data %>% filter(fi_comb_group == group_name)
  
  fit <- cph(
    Surv(time_years_final, event_cvd_cs) ~
      rcs(ldl_10, 4) +           # 4 节点 RCS
      age_10 + gender_2011 +
      edu_level_2011 + is_married_2011 +
      smoke_2011 + drink_2011 +
      drug_lipid_2011 + drug_hibp_2011 + drug_diab_2011,
    data    = dat_sub,
    weights = wgt_ind_adj_2011,
    x = TRUE, y = TRUE
  )
  
  p <- Predict(fit, ldl_10, ref.zero = TRUE, fun = exp)
  p_df <- as.data.frame(p)
  
  g <- ggplot(p_df, aes(x = ldl_10, y = yhat)) +
    geom_line(linewidth = 1) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2) +
    geom_hline(yintercept = 1, linetype = "dashed") +
    labs(
      title = paste("LDL-C and CVD in", group_name),
      x = "LDL-C (per 10 mg/dL)",
      y = "Hazard Ratio for CVD"
    ) +
    theme_bw(base_size = 12)
  
  return(list(
    fit  = fit,
    pred = p_df,
    plot = g
  ))
}

# ------------------------------
# 生成所有联合分组的 RCS 图
# ------------------------------
res_all <- levels(df_merged$fi_comb_group) %>%
  map(~ plot_rcs_by_group_gg(df_merged, .x))

# 拼图 3x3
wrap_plots(map(res_all, "plot"), ncol = 3)


fit_int_rcs <- cph(
  Surv(time_years_final, event_cvd_cs) ~
    rcs(ldl_10, 4) * fi_comb_group +
    age_10 + gender_2011 +
    edu_level_2011 + is_married_2011 +
    smoke_2011 + drink_2011 +
    drug_lipid_2011 + drug_hibp_2011 + drug_diab_2011,
  data    = df_merged,
  weights = wgt_ind_adj_2011,
  x = TRUE, y = TRUE
)

anova(fit_int_rcs)





#三、从 delta_fi_group 拆分三组（规范做法）


df_fi_improved <- df_merged %>%
  filter(delta_fi_group == "Improved")

df_fi_stable <- df_merged %>%
  filter(delta_fi_group == "Stable")

df_fi_worsened <- df_merged %>%
  filter(delta_fi_group == "Worsened")



#四、rms 必须的设置
library(rms)

dd <- datadist(df_merged)
options(datadist = "dd")

#五、统一 Cox + RCS 模型（完全一致，才能对比）
fit_rcs_cox <- function(data){
  cph(
    Surv(time_years_final, event_cvd_cs) ~
      rcs(ldl_10, 4) +
      age_10 +
      gender_2011 +
      bmi_2011 +
      smoke_2011 +
      drink_2011 +
      drug_lipid_2011 +
      drug_hibp_2011 +
      drug_diab_2011,
    data    = data,
    weights = wgt_ind_adj_2011,
    x = TRUE,
    y = TRUE,
    surv = TRUE
  )
}

#六、分别拟合三组模型
fit_improved <- fit_rcs_cox(df_fi_improved)
fit_stable   <- fit_rcs_cox(df_fi_stable)
fit_worsened <- fit_rcs_cox(df_fi_worsened)

#七、RCS 预测（HR = 1，95% CI 自动算）
get_rcs_pred <- function(fit, group_name){
  p <- Predict(
    fit,
    ldl_10,
    ref.zero = TRUE,
    fun = exp
  )
  
  as.data.frame(p) %>%
    mutate(delta_fi_group = group_name)
}

#八、合并三组预测结果
df_plot_rcs <- bind_rows(
  get_rcs_pred(fit_improved, "Improved"),
  get_rcs_pred(fit_stable,   "Stable"),
  get_rcs_pred(fit_worsened, "Worsened")
)

#九、95% CI 清晰展示（三组同图）
library(ggplot2)

ggplot(
  df_plot_rcs,
  aes(
    x = ldl_10,
    y = yhat,
    color = delta_fi_group,
    fill  = delta_fi_group
  )
) +
  geom_line(size = 1.2) +
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    alpha = 0.18,
    color = NA
  ) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    color = "gray40"
  ) +
  labs(
    x = "LDL-C (per 10 mg/dL)",
    y = "Hazard Ratio for CVD",
    color = "ΔFI group",
    fill  = "ΔFI group"
  ) +
  theme_classic() +
  theme(
    legend.position = "top"
  )







#降脂药是否影响

#一、准备工作
# ============================================================
# 0. 加载必要包
# ============================================================
library(survival)
library(rms)
library(dplyr)
library(ggplot2)

#检查非线性
fit_hw_linear <- cph(
  Surv(time_years_final, event_cvd_cs) ~
    ldl_10 +
    age_10 + gender_2011 +
    edu_level_2011 + is_married_2011 +
    smoke_2011 + drink_2011 +
    drug_hibp_2011 + drug_diab_2011,
  data = df_hw_no_lipid,
  weights = wgt_ind_adj_2011,
  x = TRUE,
  y = TRUE
)

fit_hw_rcs <- cph(
  Surv(time_years_final, event_cvd_cs) ~
    rcs(ldl_10, 4) +
    age_10 + gender_2011 +
    edu_level_2011 + is_married_2011 +
    smoke_2011 + drink_2011 +
    drug_hibp_2011 + drug_diab_2011,
  data = df_hw_no_lipid,
  weights = wgt_ind_adj_2011,
  x = TRUE,
  y = TRUE
)

anova(fit_hw_rcs)


#二、构建两组数据（是否使用降脂药）
# ============================================================
# 1. 构建是否使用降脂药的数据集
# ============================================================

df_hw_no_lipid <- df_merged %>%
  filter(
    fi_comb_group == "High_Worsened",
    drug_lipid_2011 == 0
  )

df_hw_lipid <- df_merged %>%
  filter(
    fi_comb_group == "High_Worsened",
    drug_lipid_2011 == 1
  )




#三、RCS-Cox 模型（未用降脂药）
# ============================================================
# 2. High_Worsened + 未用降脂药：RCS Cox
# ============================================================

dd <- datadist(df_hw_no_lipid)
options(datadist = "dd")

fit_hw_no_lipid <- cph(
  Surv(time_years_final, event_cvd_cs) ~
    rcs(ldl_10, 4) +
    age_10 + gender_2011 +
    edu_level_2011 + is_married_2011 +
    smoke_2011 + drink_2011 +
    drug_hibp_2011 + drug_diab_2011,
  data    = df_hw_no_lipid,
  weights = wgt_ind_adj_2011,
  x = TRUE,
  y = TRUE
)

#四、RCS-Cox 模型（使用降脂药）

# ============================================================
# 3. High_Worsened + 使用降脂药：RCS Cox
# ============================================================

dd <- datadist(df_hw_lipid)
options(datadist = "dd")

fit_hw_lipid <- cph(
  Surv(time_years_final, event_cvd_cs) ~
    rcs(ldl_10, 4) +
    age_10 + gender_2011 +
    edu_level_2011 + is_married_2011 +
    smoke_2011 + drink_2011 +
    drug_hibp_2011 + drug_diab_2011,
  data    = df_hw_lipid,
  weights = wgt_ind_adj_2011,
  x = TRUE,
  y = TRUE
)

#五、提取 RCS 预测值（HR 曲线）
#5.1 未用降脂药
pred_no_lipid <- Predict(
  fit_hw_no_lipid,
  ldl_10,
  fun = exp,
  ref.zero = TRUE
)

df_pred_no_lipid <- as.data.frame(pred_no_lipid) %>%
  mutate(group = "No lipid-lowering therapy")

#5.2 使用降脂药
pred_lipid <- Predict(
  fit_hw_lipid,
  ldl_10,
  fun = exp,
  ref.zero = TRUE
)

df_pred_lipid <- as.data.frame(pred_lipid) %>%
  mutate(group = "With lipid-lowering therapy")

#5.3 合并用于绘图
df_plot <- bind_rows(df_pred_no_lipid, df_pred_lipid)

#六、绘图（重点部分）
#6.1 主图：两条 RCS 曲线 + 95% CI
ggplot(df_plot, aes(x = ldl_10, y = yhat, color = group, fill = group)) +
  geom_line(size = 1.2) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, color = NA) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  scale_y_log10() +
  labs(
    x = "LDL-C (per 10 mg/dL)",
    y = "Hazard Ratio for CVD (log scale)",
    color = "",
    fill  = ""
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank()
  )



#low-worsen组
  fit_lw_linear_noweight <- cph(
  Surv(time_years_final, event_cvd_cs) ~
    ldl_10 +
    age_10 + gender_2011 +
    edu_level_2011 + is_married_2011 +
    smoke_2011 + drink_2011 +
    drug_hibp_2011 + drug_diab_2011,
  data = df_lw_no_lipid,
  x = TRUE,
  y = TRUE
)

dd <- datadist(df_lw_no_lipid)
options(datadist = "dd")

fit_lw_rcs_noweight <- cph(
  Surv(time_years_final, event_cvd_cs) ~
    rcs(ldl_10, 4) +
    age_10 + gender_2011 +
    edu_level_2011 + is_married_2011 +
    smoke_2011 + drink_2011 +
    drug_hibp_2011 + drug_diab_2011,
  data = df_lw_no_lipid,
  x = TRUE,
  y = TRUE
)

anova(fit_lw_rcs_noweight)
