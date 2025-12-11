setwd("F:/amino acid analysis/必需氨基酸膳食轨迹/放宽酒精/try_ab_fit4cox")
best_fit <- try_ab_fit4   # 假设 fit4 是你选中的最佳类数

names(best_fit$pprob)
class_assign <- best_fit$pprob %>%
  as.data.frame() %>%
  # pprob 通常有列 "id" (个体ID), "class", "prob", etc.
  # 如果列名不完全一致，可以先查看 names(best_fit$pprob)
  rename(
    eid = eid,
    traj_class = class
  )

# 确保 eid 类型一致
class_assign <- class_assign %>%
  mutate(eid = as.numeric(eid))

# 把轨迹类别合并回你全量的长表（diet_cardio_with_cov）
diet_liver_with_traj <- diet_liver_merged %>%
  mutate(eid = as.numeric(eid)) %>%
  left_join(class_assign %>% select(eid, traj_class),
            by = "eid")

#计算能量摄入平均值

diet_liver_with_traj <- diet_liver_with_traj %>%
  group_by(eid) %>%
  mutate(energy_mean = mean(`208`, na.rm = TRUE),
  )
#添加种族协变量
# 更稳健的首个非缺失工具
first_non_na <- function(x) {
  y <- x[!is.na(x)]
  if (length(y) == 0) NA else y[1]
}

# 1) 在 covmore_data 里做一张 eid -> 种族 的映射，并去重
race_map <- covmore_data %>%
  transmute(eid, race = p21000_i0) %>%
  group_by(eid) %>%
  summarise(race = first_non_na(race), .groups = "drop")   # 每个 eid 一条

# 2) 左连接到 diet_liver_with_traj
diet_liver_with_traj <- diet_liver_with_traj %>%
  left_join(race_map, by = "eid")   # 新增一列 race


#四、合并 traj_class 和协变量
covars_per_person <- diet_liver_with_traj %>%
  mutate(eid = as.character(eid)) %>%
  group_by(eid) %>%
  summarise(
    traj_class   = first_non_na(traj_class),
    p21003_i0    = first_non_na(p21003_i0),   # age (continuous)
    p31          = first_non_na(p31),         # sex (Male/Female)
    p22189       = first_non_na(p22189),      # Townsend deprivation index
    p21001_i0    = first_non_na(p21001_i0),   # BMI
    p6138_i0     = first_non_na(p6138_i0),    # education levels
    p20116_i0    = first_non_na(p20116_i0),   # smoking
    p20117_i0    = first_non_na(p20117_i0),   # alcohol drinking
    p22032_i0    = first_non_na(p22032_i0),   # physical activity
    ELs_Knuppel  =first_non_na(ELs_Knuppel),
    ELs_Stubbendor=first_non_na(ELs_Stubbendor),
    diabetes_status=first_non_na(diabetes_status),
    hypertension_status=first_non_na(hypertension_status),
    hyperlipidemia_status=first_non_na(hyperlipidemia_status),
    metabolic_status=first_non_na(metabolic_status),
    dili_drug_user=first_non_na(dili_drug_user),
    SBP_mean     = first_non_na(SBP_mean),
    DBP_mean     =first_non_na(DBP_mean),
    AGE         =first_non_na( AGE),
    BMI         =first_non_na(BMI),
    TDI         =first_non_na(TDI), 
    energy     =first_non_na(energy_mean),
    race      =first_non_na(race),
    .groups = "drop"
  )
#五、拼出 Cox 的最终分析数据集
analysis_df <- surv_data %>%
  mutate(eid = as.character(eid)) %>%
  inner_join(covars_per_person, by = "eid") %>%
  mutate(
    # 因子化分组变量，以便 Cox 模型估计各类别HR
    traj_class = factor(traj_class),
    # 选一个参考组，比如 class1 当参考（你可以换成你想的类）
    traj_class = relevel(traj_class, ref = levels(traj_class)[2]),
    
    p31        = factor(p31),        # sex
    p6138_i0   = factor(p6138_i0),   # education
    p20116_i0  = factor(p20116_i0),  # smoking
    p20117_i0  = factor(p20117_i0),  # alcohol
    p22032_i0  = factor(p22032_i0),   # physical activity
    race       = factor(race),
    diabetes_status= factor(diabetes_status),
    hypertension_status=factor(hypertension_status),
    hyperlipidemia_status=factor(hyperlipidemia_status),
    metabolic_status=factor(metabolic_status),
    dili_drug_user=factor(dili_drug_user),
    AGE = factor(AGE),
    BMI =factor(BMI),
    TDI =factor(TDI)
    
    # 其余连续变量就保持数值型：年龄p21003_i0、Townsend p22189、BMI p21001_i0
  )

library(survival)
options(stringsAsFactors = FALSE)
analysis_df$traj_class <- relevel(factor(analysis_df$traj_class), ref = "1")

stopifnot(exists("analysis_df"))          # 你的分析数据集
traj_ref_level    <- "1"                  # traj_class 参考组；若为 NULL 则不改
out_dir           <- "cox_batch_outputs"  # 输出目录
use_common_complete <- FALSE              # 是否启用“共同完整样本”拟合
do_parallel       <- FALSE                # 是否启用并行
workers           <- max(1, parallel::detectCores() - 1)
ph_test_top_k     <- 0                    # 对 AIC 最小的前 K 个模型做 cox.zph，0 表示不做

## 生存时间与结局变量名（你的数据里是这两个）
time_var  <- "time_years"
event_var <- "event_status"

## ---- 协变量分组（已经按你的约束设定） ----
## 年龄：必选，连续或分型二选一
age_choices <- list(
  cont = "p21003_i0",
  cat  = "AGE"
)

## BMI：可以不进；若进，只能选连续或分型之一
bmi_choices <- list(
  none = character(0),
  cont = "p21001_i0",
  cat  = "BMI"
)

## TDI：必选，连续或分型二选一
tdi_choices <- list(
  cont = "p22189",
  cat  = "TDI"
)

## 教育：必选（此处只有 1 种形式）
edu_choices <- list(
  cont = "p6138_i0"
)

## 代谢相关：metabolic_status 与 3 个单独变量互斥
meta_components <- c("diabetes_status",
                     "hypertension_status",
                     "hyperlipidemia_status")

## 其它可选变量（4 个：吸烟、饮酒、体力活动、肝毒药物）
other_vars <- c("p20116_i0", "p20117_i0", "p22032_i0", "dili_drug_user")

## 必选固定变量：sex、energy、race
always_on <- c("p31", "energy"
               , "race")

## 两个 EL 膳食评分：二选一
diet_choices <- list(
  Stubbendor = "ELs_Stubbendor",
  Knuppel    = "ELs_Knuppel"
)


## ===== 期望类型（存在则矫正；若已正确可略） ===================
## 这些变量如果存在，会被强制转为 factor
expect_factor <- c(
  "traj_class",
  "AGE", "BMI", "TDI",
  "p31", "p6138_i0", "race",
  "p20116_i0", "p20117_i0", "p22032_i0", "dili_drug_user",
  "diabetes_status", "hypertension_status", "hyperlipidemia_status",
  "metabolic_status"
)

## 这些变量如果存在，会被强制转为 numeric
expect_numeric <- c(
  "p21003_i0", "p21001_i0", "p22189",
  time_var, event_var,
  "ELs_Stubbendor", "ELs_Knuppel"
  ,"energy"
)

## ===== 准备数据：复制一份，做类型和参照矫正 ====================
df <- analysis_df

# 类型矫正
for (v in intersect(expect_factor, names(df))) {
  if (!is.factor(df[[v]])) df[[v]] <- factor(df[[v]])
}
for (v in intersect(expect_numeric, names(df))) {
  if (!is.numeric(df[[v]])) df[[v]] <- suppressWarnings(as.numeric(df[[v]]))
}

# traj_class 参考水平
if (!is.null(traj_ref_level)) {
  if (!is.factor(df$traj_class)) df$traj_class <- factor(df$traj_class)
  if (traj_ref_level %in% levels(df$traj_class)) {
    df$traj_class <- stats::relevel(df$traj_class, ref = traj_ref_level)
  } else {
    warning("指定的 traj_ref_level 不在现有水平中，保持原样。")
  }
}


## ===== 组合枚举：生成所有满足约束的公式 ========================

# 幂集生成工具：返回所有子集（含空集）
powerset <- function(x) {
  out <- list(character(0))
  if (length(x) == 0) return(out)
  for (k in seq_along(x)) {
    cmb <- combn(x, k, simplify = FALSE)
    out <- c(out, cmb)
  }
  out
}

## 代谢相关允许集合：
## 1) 仅 metabolic_status；2) meta_components 的任意子集（含空集）
meta_sets  <- c(list("metabolic_status"), powerset(meta_components))
other_sets <- powerset(other_vars)

age_keys  <- names(age_choices)
bmi_keys  <- names(bmi_choices)
tdi_keys  <- names(tdi_choices)
edu_keys  <- names(edu_choices)
diet_keys <- names(diet_choices)

formula_rows <- list()
row_id <- 0L

for (ak in age_keys) {
  for (bk in bmi_keys) {
    for (tk in tdi_keys) {
      for (ek in edu_keys) {
        for (dk in diet_keys) {        # EL 评分二选一
          for (mset in meta_sets) {
            for (oset in other_sets) {
              
              row_id <- row_id + 1L
              
              covars <- c(
                age_choices[[ak]],
                bmi_choices[[bk]],
                tdi_choices[[tk]],
                edu_choices[[ek]],
                always_on,              # sex + energy + race 必选
                diet_choices[[dk]],     # 一个 EL 评分
                mset,                   # 代谢相关选择
                oset                    # 其它 4 个可选变量的子集
              )
              
              # 便于追踪的标签
              meta_label <- if (length(mset) == 0) {
                "meta:none"
              } else if (identical(mset, c("metabolic_status"))) {
                "meta:agg"
              } else {
                paste0("meta:", paste(mset, collapse = "+"))
              }
              
              other_label <- if (length(oset) == 0) {
                "opt:none"
              } else {
                paste0("opt:", paste(oset, collapse = "+"))
              }
              
              diet_label <- paste0("diet:", diet_choices[[dk]])
              
              f_str <- paste0(
                "Surv(", time_var, ", ", event_var, ") ~ traj_class + ",
                paste(covars, collapse = " + ")
              )
              
              formula_rows[[row_id]] <- data.frame(
                model_id    = row_id,
                formula     = f_str,
                age_choice  = ak,
                bmi_choice  = bk,
                tdi_choice  = tk,
                edu         = ek,
                diet        = diet_label,
                meta        = meta_label,
                others      = other_label,
                covar_count = length(covars),
                stringsAsFactors = FALSE
              )
            }
          }
        }
      }
    }
  }
}

formulas_df <- do.call(rbind, formula_rows)

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
write.csv(formulas_df, file.path(out_dir, "formulas.csv"), row.names = FALSE)
cat(sprintf("已写出 %s 条公式到 %s/formulas.csv\n", nrow(formulas_df), out_dir))

## =====（可选）共同完整样本 =====
if (ph_test_top_k > 0){token_vars <- unique(unlist(strsplit(
  gsub(
    paste0("Surv\\((", time_var, ",\\s*", event_var, ")\\)\\s*~\\s*traj_class\\s*\\+\\s*"),
    "",
    formulas_df$formula
  ),
  "\\s*\\+\\s*"
)))
keep <- unique(c(time_var, event_var, "traj_class", token_vars))

keep <- intersect(keep, names(df))
df_common <- stats::na.omit(df[, keep, drop = FALSE])
cat(sprintf("共同完整样本：%d 行（变量数 %d）\n", nrow(df_common), length(keep)))
}

## ===== 拟合函数 =====
fit_one <- function(row) {
  out <- try({
    fml <- as.formula(row$formula)
    dat <- if (use_common_complete) df_common else df
    
    fit <- coxph(fml, data = dat, ties = "efron",
                 model = TRUE, y = TRUE, x = FALSE, singular.ok = TRUE)
    
    sm <- summary(fit)
    ll <- as.numeric(logLik(fit))
    aic <- AIC(fit)
    bic <- BIC(fit)
    n <- fit$n
    nevent <- fit$nevent
    k <- length(fit$coefficients)
    
    # C-index
    lp <- stats::predict(fit, type = "lp")
    sc <- survival::survConcordance(fit$y ~ lp)
    c_index <- unname(sc$concordance)
    
    # 提取 traj_class 的 HR 与 CI（用 summary(fit)$conf.int 更稳）
    conf_tab <- sm$conf.int
    coef_tab <- sm$coefficients
    rn <- rownames(coef_tab)
    keep_idx <- grep("^traj_class", rn)
    traj_rows <- NULL
    if (length(keep_idx) > 0) {
      rn_keep <- rn[keep_idx]
      traj_rows <- data.frame(
        model_id = row$model_id,
        contrast = rn_keep,
        HR = conf_tab[rn_keep, "exp(coef)"],
        LCL = conf_tab[rn_keep, "lower .95"],
        UCL = conf_tab[rn_keep, "upper .95"],
        p = coef_tab[rn_keep, "Pr(>|z|)"],
        stringsAsFactors = FALSE
      )
    }
    
    list(
      status = "ok",
      model = fit,
      model_summary = data.frame(
        model_id = row$model_id,
        n = n,
        events = nevent,
        k = k,
        logLik = ll,
        AIC = aic,
        BIC = bic,
        C_index = c_index,
        age_choice = row$age_choice,
        bmi_choice = row$bmi_choice,
        tdi_choice = row$tdi_choice,
        edu = row$edu,
        diet = row$diet,
        meta = row$meta,
        others = row$others,
        covar_count = row$covar_count,
        stringsAsFactors = FALSE
      ),
      traj_effects = traj_rows
    )
  }, silent = TRUE)
  
  if (inherits(out, "try-error")) {
    return(list(
      status = "error",
      error_message = as.character(out),
      model_summary = data.frame(
        model_id = row$model_id,
        n = NA, events = NA, k = NA,
        logLik = NA, AIC = NA, BIC = NA, C_index = NA,
        age_choice = row$age_choice,
        bmi_choice = row$bmi_choice,
        tdi_choice = row$tdi_choice,
        edu = row$edu,
        diet = row$diet,
        meta = row$meta,
        others = row$others,
        covar_count = row$covar_count,
        stringsAsFactors = FALSE
      ),
      traj_effects = NULL
    ))
  }
  out
}

## ===== 拟合全部模型（可并行） =====
if (do_parallel) {
  if (!requireNamespace("future.apply", quietly = TRUE)) {
    warning("未安装 future.apply，将改为串行运行。")
    do_parallel <- FALSE
  } else {
    future::plan(future::multisession, workers = workers)
    fit_list <- future.apply::future_lapply(seq_len(nrow(formulas_df)), function(i) {
      fit_one(formulas_df[i, ])
    }, future.seed = TRUE)
    future::plan(future::sequential)
  }
}

if (!do_parallel) {
  fit_list <- lapply(seq_len(nrow(formulas_df)), function(i) {
    if (i %% 100 == 0) cat(sprintf("拟合进度：%d / %d\n", i, nrow(formulas_df)))
    fit_one(formulas_df[i, ])
  })
}

## ===== 汇总结果 =====
model_tbl <- do.call(rbind, lapply(fit_list, `[[`, "model_summary"))
traj_tbl  <- do.call(rbind, lapply(fit_list, `[[`, "traj_effects"))

ord <- order(model_tbl$AIC, na.last = TRUE)
model_tbl <- model_tbl[ord, , drop = FALSE]

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
write.csv(model_tbl, file.path(out_dir, "model_summary.csv"), row.names = FALSE)
if (!is.null(traj_tbl) && nrow(traj_tbl) > 0) {
  traj_tbl$AIC_rank <- match(traj_tbl$model_id, model_tbl$model_id)
  traj_tbl <- traj_tbl[order(traj_tbl$AIC_rank, traj_tbl$model_id, traj_tbl$contrast), ]
  write.csv(traj_tbl[, setdiff(names(traj_tbl), "AIC_rank")],
            file.path(out_dir, "traj_effects.csv"), row.names = FALSE)
}
cat(sprintf("完成：%s/model_summary.csv 与 %s/traj_effects.csv\n", out_dir, out_dir))

## =====（可选）对最优前 K 个模型做 PH 假设检验 =====
if (ph_test_top_k > 0) {
  top_ids <- head(model_tbl$model_id[is.finite(model_tbl$AIC)], ph_test_top_k)
  ph_out <- list()
  for (i in seq_along(fit_list)) {
    obj <- fit_list[[i]]
    if (obj$status == "ok" && obj$model_summary$model_id %in% top_ids) {
      cz <- try(cox.zph(obj$model), silent = TRUE)
      if (!inherits(cz, "try-error")) {
        ph_out[[length(ph_out)+1]] <- data.frame(
          model_id = obj$model_summary$model_id,
          term = rownames(cz$table),
          rho = cz$table[, "rho"],
          chisq = cz$table[, "chisq"],
          p = cz$table[, "p"],
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (length(ph_out)) {
    ph_tbl <- do.call(rbind, ph_out)
    write.csv(ph_tbl, file.path(out_dir, "ph_test_topK.csv"), row.names = FALSE)
    cat(sprintf("PH 检验已输出：%s/ph_test_topK.csv\n", out_dir))
  }
}































setwd("F:/amino acid analysis/必需氨基酸膳食轨迹/放宽酒精/thr_ab_fit4cox")
best_fit <- thr_ab_fit4   # 假设 fit4 是你选中的最佳类数

names(best_fit$pprob)
class_assign <- best_fit$pprob %>%
  as.data.frame() %>%
  # pprob 通常有列 "id" (个体ID), "class", "prob", etc.
  # 如果列名不完全一致，可以先查看 names(best_fit$pprob)
  rename(
    eid = eid,
    traj_class = class
  )

# 确保 eid 类型一致
class_assign <- class_assign %>%
  mutate(eid = as.numeric(eid))

# 把轨迹类别合并回你全量的长表（diet_cardio_with_cov）
diet_liver_with_traj <- diet_liver_merged %>%
  mutate(eid = as.numeric(eid)) %>%
  left_join(class_assign %>% select(eid, traj_class),
            by = "eid")

#计算能量摄入平均值

diet_liver_with_traj <- diet_liver_with_traj %>%
  group_by(eid) %>%
  mutate(energy_mean = mean(`208`, na.rm = TRUE),
  )
#添加种族协变量
# 更稳健的首个非缺失工具
first_non_na <- function(x) {
  y <- x[!is.na(x)]
  if (length(y) == 0) NA else y[1]
}

# 1) 在 covmore_data 里做一张 eid -> 种族 的映射，并去重
race_map <- covmore_data %>%
  transmute(eid, race = p21000_i0) %>%
  group_by(eid) %>%
  summarise(race = first_non_na(race), .groups = "drop")   # 每个 eid 一条

# 2) 左连接到 diet_liver_with_traj
diet_liver_with_traj <- diet_liver_with_traj %>%
  left_join(race_map, by = "eid")   # 新增一列 race


#四、合并 traj_class 和协变量
covars_per_person <- diet_liver_with_traj %>%
  mutate(eid = as.character(eid)) %>%
  group_by(eid) %>%
  summarise(
    traj_class   = first_non_na(traj_class),
    p21003_i0    = first_non_na(p21003_i0),   # age (continuous)
    p31          = first_non_na(p31),         # sex (Male/Female)
    p22189       = first_non_na(p22189),      # Townsend deprivation index
    p21001_i0    = first_non_na(p21001_i0),   # BMI
    p6138_i0     = first_non_na(p6138_i0),    # education levels
    p20116_i0    = first_non_na(p20116_i0),   # smoking
    p20117_i0    = first_non_na(p20117_i0),   # alcohol drinking
    p22032_i0    = first_non_na(p22032_i0),   # physical activity
    ELs_Knuppel  =first_non_na(ELs_Knuppel),
    ELs_Stubbendor=first_non_na(ELs_Stubbendor),
    diabetes_status=first_non_na(diabetes_status),
    hypertension_status=first_non_na(hypertension_status),
    hyperlipidemia_status=first_non_na(hyperlipidemia_status),
    metabolic_status=first_non_na(metabolic_status),
    dili_drug_user=first_non_na(dili_drug_user),
    SBP_mean     = first_non_na(SBP_mean),
    DBP_mean     =first_non_na(DBP_mean),
    AGE         =first_non_na( AGE),
    BMI         =first_non_na(BMI),
    TDI         =first_non_na(TDI), 
    energy     =first_non_na(energy_mean),
    race      =first_non_na(race),
    .groups = "drop"
  )
#五、拼出 Cox 的最终分析数据集
analysis_df <- surv_data %>%
  mutate(eid = as.character(eid)) %>%
  inner_join(covars_per_person, by = "eid") %>%
  mutate(
    # 因子化分组变量，以便 Cox 模型估计各类别HR
    traj_class = factor(traj_class),
    # 选一个参考组，比如 class1 当参考（你可以换成你想的类）
    traj_class = relevel(traj_class, ref = levels(traj_class)[2]),
    
    p31        = factor(p31),        # sex
    p6138_i0   = factor(p6138_i0),   # education
    p20116_i0  = factor(p20116_i0),  # smoking
    p20117_i0  = factor(p20117_i0),  # alcohol
    p22032_i0  = factor(p22032_i0),   # physical activity
    race       = factor(race),
    diabetes_status= factor(diabetes_status),
    hypertension_status=factor(hypertension_status),
    hyperlipidemia_status=factor(hyperlipidemia_status),
    metabolic_status=factor(metabolic_status),
    dili_drug_user=factor(dili_drug_user),
    AGE = factor(AGE),
    BMI =factor(BMI),
    TDI =factor(TDI)
    
    # 其余连续变量就保持数值型：年龄p21003_i0、Townsend p22189、BMI p21001_i0
  )

library(survival)
options(stringsAsFactors = FALSE)
analysis_df$traj_class <- relevel(factor(analysis_df$traj_class), ref = "1")

stopifnot(exists("analysis_df"))          # 你的分析数据集
traj_ref_level    <- "1"                  # traj_class 参考组；若为 NULL 则不改
out_dir           <- "cox_batch_outputs"  # 输出目录
use_common_complete <- FALSE              # 是否启用“共同完整样本”拟合
do_parallel       <- FALSE                # 是否启用并行
workers           <- max(1, parallel::detectCores() - 1)
ph_test_top_k     <- 0                    # 对 AIC 最小的前 K 个模型做 cox.zph，0 表示不做

## 生存时间与结局变量名（你的数据里是这两个）
time_var  <- "time_years"
event_var <- "event_status"

## ---- 协变量分组（已经按你的约束设定） ----
## 年龄：必选，连续或分型二选一
age_choices <- list(
  cont = "p21003_i0",
  cat  = "AGE"
)

## BMI：可以不进；若进，只能选连续或分型之一
bmi_choices <- list(
  none = character(0),
  cont = "p21001_i0",
  cat  = "BMI"
)

## TDI：必选，连续或分型二选一
tdi_choices <- list(
  cont = "p22189",
  cat  = "TDI"
)

## 教育：必选（此处只有 1 种形式）
edu_choices <- list(
  cont = "p6138_i0"
)

## 代谢相关：metabolic_status 与 3 个单独变量互斥
meta_components <- c("diabetes_status",
                     "hypertension_status",
                     "hyperlipidemia_status")

## 其它可选变量（4 个：吸烟、饮酒、体力活动、肝毒药物）
other_vars <- c("p20116_i0", "p20117_i0", "p22032_i0", "dili_drug_user")

## 必选固定变量：sex、energy、race
always_on <- c("p31", "energy"
               , "race")

## 两个 EL 膳食评分：二选一
diet_choices <- list(
  Stubbendor = "ELs_Stubbendor",
  Knuppel    = "ELs_Knuppel"
)


## ===== 期望类型（存在则矫正；若已正确可略） ===================
## 这些变量如果存在，会被强制转为 factor
expect_factor <- c(
  "traj_class",
  "AGE", "BMI", "TDI",
  "p31", "p6138_i0", "race",
  "p20116_i0", "p20117_i0", "p22032_i0", "dili_drug_user",
  "diabetes_status", "hypertension_status", "hyperlipidemia_status",
  "metabolic_status"
)

## 这些变量如果存在，会被强制转为 numeric
expect_numeric <- c(
  "p21003_i0", "p21001_i0", "p22189",
  time_var, event_var,
  "ELs_Stubbendor", "ELs_Knuppel"
  ,"energy"
)

## ===== 准备数据：复制一份，做类型和参照矫正 ====================
df <- analysis_df

# 类型矫正
for (v in intersect(expect_factor, names(df))) {
  if (!is.factor(df[[v]])) df[[v]] <- factor(df[[v]])
}
for (v in intersect(expect_numeric, names(df))) {
  if (!is.numeric(df[[v]])) df[[v]] <- suppressWarnings(as.numeric(df[[v]]))
}

# traj_class 参考水平
if (!is.null(traj_ref_level)) {
  if (!is.factor(df$traj_class)) df$traj_class <- factor(df$traj_class)
  if (traj_ref_level %in% levels(df$traj_class)) {
    df$traj_class <- stats::relevel(df$traj_class, ref = traj_ref_level)
  } else {
    warning("指定的 traj_ref_level 不在现有水平中，保持原样。")
  }
}


## ===== 组合枚举：生成所有满足约束的公式 ========================

# 幂集生成工具：返回所有子集（含空集）
powerset <- function(x) {
  out <- list(character(0))
  if (length(x) == 0) return(out)
  for (k in seq_along(x)) {
    cmb <- combn(x, k, simplify = FALSE)
    out <- c(out, cmb)
  }
  out
}

## 代谢相关允许集合：
## 1) 仅 metabolic_status；2) meta_components 的任意子集（含空集）
meta_sets  <- c(list("metabolic_status"), powerset(meta_components))
other_sets <- powerset(other_vars)

age_keys  <- names(age_choices)
bmi_keys  <- names(bmi_choices)
tdi_keys  <- names(tdi_choices)
edu_keys  <- names(edu_choices)
diet_keys <- names(diet_choices)

formula_rows <- list()
row_id <- 0L

for (ak in age_keys) {
  for (bk in bmi_keys) {
    for (tk in tdi_keys) {
      for (ek in edu_keys) {
        for (dk in diet_keys) {        # EL 评分二选一
          for (mset in meta_sets) {
            for (oset in other_sets) {
              
              row_id <- row_id + 1L
              
              covars <- c(
                age_choices[[ak]],
                bmi_choices[[bk]],
                tdi_choices[[tk]],
                edu_choices[[ek]],
                always_on,              # sex + energy + race 必选
                diet_choices[[dk]],     # 一个 EL 评分
                mset,                   # 代谢相关选择
                oset                    # 其它 4 个可选变量的子集
              )
              
              # 便于追踪的标签
              meta_label <- if (length(mset) == 0) {
                "meta:none"
              } else if (identical(mset, c("metabolic_status"))) {
                "meta:agg"
              } else {
                paste0("meta:", paste(mset, collapse = "+"))
              }
              
              other_label <- if (length(oset) == 0) {
                "opt:none"
              } else {
                paste0("opt:", paste(oset, collapse = "+"))
              }
              
              diet_label <- paste0("diet:", diet_choices[[dk]])
              
              f_str <- paste0(
                "Surv(", time_var, ", ", event_var, ") ~ traj_class + ",
                paste(covars, collapse = " + ")
              )
              
              formula_rows[[row_id]] <- data.frame(
                model_id    = row_id,
                formula     = f_str,
                age_choice  = ak,
                bmi_choice  = bk,
                tdi_choice  = tk,
                edu         = ek,
                diet        = diet_label,
                meta        = meta_label,
                others      = other_label,
                covar_count = length(covars),
                stringsAsFactors = FALSE
              )
            }
          }
        }
      }
    }
  }
}

formulas_df <- do.call(rbind, formula_rows)

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
write.csv(formulas_df, file.path(out_dir, "formulas.csv"), row.names = FALSE)
cat(sprintf("已写出 %s 条公式到 %s/formulas.csv\n", nrow(formulas_df), out_dir))

## =====（可选）共同完整样本 =====
if (ph_test_top_k > 0){token_vars <- unique(unlist(strsplit(
  gsub(
    paste0("Surv\\((", time_var, ",\\s*", event_var, ")\\)\\s*~\\s*traj_class\\s*\\+\\s*"),
    "",
    formulas_df$formula
  ),
  "\\s*\\+\\s*"
)))
keep <- unique(c(time_var, event_var, "traj_class", token_vars))

keep <- intersect(keep, names(df))
df_common <- stats::na.omit(df[, keep, drop = FALSE])
cat(sprintf("共同完整样本：%d 行（变量数 %d）\n", nrow(df_common), length(keep)))
}

## ===== 拟合函数 =====
fit_one <- function(row) {
  out <- try({
    fml <- as.formula(row$formula)
    dat <- if (use_common_complete) df_common else df
    
    fit <- coxph(fml, data = dat, ties = "efron",
                 model = TRUE, y = TRUE, x = FALSE, singular.ok = TRUE)
    
    sm <- summary(fit)
    ll <- as.numeric(logLik(fit))
    aic <- AIC(fit)
    bic <- BIC(fit)
    n <- fit$n
    nevent <- fit$nevent
    k <- length(fit$coefficients)
    
    # C-index
    lp <- stats::predict(fit, type = "lp")
    sc <- survival::survConcordance(fit$y ~ lp)
    c_index <- unname(sc$concordance)
    
    # 提取 traj_class 的 HR 与 CI（用 summary(fit)$conf.int 更稳）
    conf_tab <- sm$conf.int
    coef_tab <- sm$coefficients
    rn <- rownames(coef_tab)
    keep_idx <- grep("^traj_class", rn)
    traj_rows <- NULL
    if (length(keep_idx) > 0) {
      rn_keep <- rn[keep_idx]
      traj_rows <- data.frame(
        model_id = row$model_id,
        contrast = rn_keep,
        HR = conf_tab[rn_keep, "exp(coef)"],
        LCL = conf_tab[rn_keep, "lower .95"],
        UCL = conf_tab[rn_keep, "upper .95"],
        p = coef_tab[rn_keep, "Pr(>|z|)"],
        stringsAsFactors = FALSE
      )
    }
    
    list(
      status = "ok",
      model = fit,
      model_summary = data.frame(
        model_id = row$model_id,
        n = n,
        events = nevent,
        k = k,
        logLik = ll,
        AIC = aic,
        BIC = bic,
        C_index = c_index,
        age_choice = row$age_choice,
        bmi_choice = row$bmi_choice,
        tdi_choice = row$tdi_choice,
        edu = row$edu,
        diet = row$diet,
        meta = row$meta,
        others = row$others,
        covar_count = row$covar_count,
        stringsAsFactors = FALSE
      ),
      traj_effects = traj_rows
    )
  }, silent = TRUE)
  
  if (inherits(out, "try-error")) {
    return(list(
      status = "error",
      error_message = as.character(out),
      model_summary = data.frame(
        model_id = row$model_id,
        n = NA, events = NA, k = NA,
        logLik = NA, AIC = NA, BIC = NA, C_index = NA,
        age_choice = row$age_choice,
        bmi_choice = row$bmi_choice,
        tdi_choice = row$tdi_choice,
        edu = row$edu,
        diet = row$diet,
        meta = row$meta,
        others = row$others,
        covar_count = row$covar_count,
        stringsAsFactors = FALSE
      ),
      traj_effects = NULL
    ))
  }
  out
}

## ===== 拟合全部模型（可并行） =====
if (do_parallel) {
  if (!requireNamespace("future.apply", quietly = TRUE)) {
    warning("未安装 future.apply，将改为串行运行。")
    do_parallel <- FALSE
  } else {
    future::plan(future::multisession, workers = workers)
    fit_list <- future.apply::future_lapply(seq_len(nrow(formulas_df)), function(i) {
      fit_one(formulas_df[i, ])
    }, future.seed = TRUE)
    future::plan(future::sequential)
  }
}

if (!do_parallel) {
  fit_list <- lapply(seq_len(nrow(formulas_df)), function(i) {
    if (i %% 100 == 0) cat(sprintf("拟合进度：%d / %d\n", i, nrow(formulas_df)))
    fit_one(formulas_df[i, ])
  })
}

## ===== 汇总结果 =====
model_tbl <- do.call(rbind, lapply(fit_list, `[[`, "model_summary"))
traj_tbl  <- do.call(rbind, lapply(fit_list, `[[`, "traj_effects"))

ord <- order(model_tbl$AIC, na.last = TRUE)
model_tbl <- model_tbl[ord, , drop = FALSE]

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
write.csv(model_tbl, file.path(out_dir, "model_summary.csv"), row.names = FALSE)
if (!is.null(traj_tbl) && nrow(traj_tbl) > 0) {
  traj_tbl$AIC_rank <- match(traj_tbl$model_id, model_tbl$model_id)
  traj_tbl <- traj_tbl[order(traj_tbl$AIC_rank, traj_tbl$model_id, traj_tbl$contrast), ]
  write.csv(traj_tbl[, setdiff(names(traj_tbl), "AIC_rank")],
            file.path(out_dir, "traj_effects.csv"), row.names = FALSE)
}
cat(sprintf("完成：%s/model_summary.csv 与 %s/traj_effects.csv\n", out_dir, out_dir))

## =====（可选）对最优前 K 个模型做 PH 假设检验 =====
if (ph_test_top_k > 0) {
  top_ids <- head(model_tbl$model_id[is.finite(model_tbl$AIC)], ph_test_top_k)
  ph_out <- list()
  for (i in seq_along(fit_list)) {
    obj <- fit_list[[i]]
    if (obj$status == "ok" && obj$model_summary$model_id %in% top_ids) {
      cz <- try(cox.zph(obj$model), silent = TRUE)
      if (!inherits(cz, "try-error")) {
        ph_out[[length(ph_out)+1]] <- data.frame(
          model_id = obj$model_summary$model_id,
          term = rownames(cz$table),
          rho = cz$table[, "rho"],
          chisq = cz$table[, "chisq"],
          p = cz$table[, "p"],
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (length(ph_out)) {
    ph_tbl <- do.call(rbind, ph_out)
    write.csv(ph_tbl, file.path(out_dir, "ph_test_topK.csv"), row.names = FALSE)
    cat(sprintf("PH 检验已输出：%s/ph_test_topK.csv\n", out_dir))
  }
}



















setwd("F:/amino acid analysis/必需氨基酸膳食轨迹/放宽酒精/iso_ab_fit4cox")
best_fit <- iso_ab_fit4   # 假设 fit4 是你选中的最佳类数

names(best_fit$pprob)
class_assign <- best_fit$pprob %>%
  as.data.frame() %>%
  # pprob 通常有列 "id" (个体ID), "class", "prob", etc.
  # 如果列名不完全一致，可以先查看 names(best_fit$pprob)
  rename(
    eid = eid,
    traj_class = class
  )

# 确保 eid 类型一致
class_assign <- class_assign %>%
  mutate(eid = as.numeric(eid))

# 把轨迹类别合并回你全量的长表（diet_cardio_with_cov）
diet_liver_with_traj <- diet_liver_merged %>%
  mutate(eid = as.numeric(eid)) %>%
  left_join(class_assign %>% select(eid, traj_class),
            by = "eid")

#计算能量摄入平均值

diet_liver_with_traj <- diet_liver_with_traj %>%
  group_by(eid) %>%
  mutate(energy_mean = mean(`208`, na.rm = TRUE),
  )
#添加种族协变量
# 更稳健的首个非缺失工具
first_non_na <- function(x) {
  y <- x[!is.na(x)]
  if (length(y) == 0) NA else y[1]
}

# 1) 在 covmore_data 里做一张 eid -> 种族 的映射，并去重
race_map <- covmore_data %>%
  transmute(eid, race = p21000_i0) %>%
  group_by(eid) %>%
  summarise(race = first_non_na(race), .groups = "drop")   # 每个 eid 一条

# 2) 左连接到 diet_liver_with_traj
diet_liver_with_traj <- diet_liver_with_traj %>%
  left_join(race_map, by = "eid")   # 新增一列 race


#四、合并 traj_class 和协变量
covars_per_person <- diet_liver_with_traj %>%
  mutate(eid = as.character(eid)) %>%
  group_by(eid) %>%
  summarise(
    traj_class   = first_non_na(traj_class),
    p21003_i0    = first_non_na(p21003_i0),   # age (continuous)
    p31          = first_non_na(p31),         # sex (Male/Female)
    p22189       = first_non_na(p22189),      # Townsend deprivation index
    p21001_i0    = first_non_na(p21001_i0),   # BMI
    p6138_i0     = first_non_na(p6138_i0),    # education levels
    p20116_i0    = first_non_na(p20116_i0),   # smoking
    p20117_i0    = first_non_na(p20117_i0),   # alcohol drinking
    p22032_i0    = first_non_na(p22032_i0),   # physical activity
    ELs_Knuppel  =first_non_na(ELs_Knuppel),
    ELs_Stubbendor=first_non_na(ELs_Stubbendor),
    diabetes_status=first_non_na(diabetes_status),
    hypertension_status=first_non_na(hypertension_status),
    hyperlipidemia_status=first_non_na(hyperlipidemia_status),
    metabolic_status=first_non_na(metabolic_status),
    dili_drug_user=first_non_na(dili_drug_user),
    SBP_mean     = first_non_na(SBP_mean),
    DBP_mean     =first_non_na(DBP_mean),
    AGE         =first_non_na( AGE),
    BMI         =first_non_na(BMI),
    TDI         =first_non_na(TDI), 
    energy     =first_non_na(energy_mean),
    race      =first_non_na(race),
    .groups = "drop"
  )
#五、拼出 Cox 的最终分析数据集
analysis_df <- surv_data %>%
  mutate(eid = as.character(eid)) %>%
  inner_join(covars_per_person, by = "eid") %>%
  mutate(
    # 因子化分组变量，以便 Cox 模型估计各类别HR
    traj_class = factor(traj_class),
    # 选一个参考组，比如 class1 当参考（你可以换成你想的类）
    traj_class = relevel(traj_class, ref = levels(traj_class)[2]),
    
    p31        = factor(p31),        # sex
    p6138_i0   = factor(p6138_i0),   # education
    p20116_i0  = factor(p20116_i0),  # smoking
    p20117_i0  = factor(p20117_i0),  # alcohol
    p22032_i0  = factor(p22032_i0),   # physical activity
    race       = factor(race),
    diabetes_status= factor(diabetes_status),
    hypertension_status=factor(hypertension_status),
    hyperlipidemia_status=factor(hyperlipidemia_status),
    metabolic_status=factor(metabolic_status),
    dili_drug_user=factor(dili_drug_user),
    AGE = factor(AGE),
    BMI =factor(BMI),
    TDI =factor(TDI)
    
    # 其余连续变量就保持数值型：年龄p21003_i0、Townsend p22189、BMI p21001_i0
  )

library(survival)
options(stringsAsFactors = FALSE)
analysis_df$traj_class <- relevel(factor(analysis_df$traj_class), ref = "1")

stopifnot(exists("analysis_df"))          # 你的分析数据集
traj_ref_level    <- "1"                  # traj_class 参考组；若为 NULL 则不改
out_dir           <- "cox_batch_outputs"  # 输出目录
use_common_complete <- FALSE              # 是否启用“共同完整样本”拟合
do_parallel       <- FALSE                # 是否启用并行
workers           <- max(1, parallel::detectCores() - 1)
ph_test_top_k     <- 0                    # 对 AIC 最小的前 K 个模型做 cox.zph，0 表示不做

## 生存时间与结局变量名（你的数据里是这两个）
time_var  <- "time_years"
event_var <- "event_status"

## ---- 协变量分组（已经按你的约束设定） ----
## 年龄：必选，连续或分型二选一
age_choices <- list(
  cont = "p21003_i0",
  cat  = "AGE"
)

## BMI：可以不进；若进，只能选连续或分型之一
bmi_choices <- list(
  none = character(0),
  cont = "p21001_i0",
  cat  = "BMI"
)

## TDI：必选，连续或分型二选一
tdi_choices <- list(
  cont = "p22189",
  cat  = "TDI"
)

## 教育：必选（此处只有 1 种形式）
edu_choices <- list(
  cont = "p6138_i0"
)

## 代谢相关：metabolic_status 与 3 个单独变量互斥
meta_components <- c("diabetes_status",
                     "hypertension_status",
                     "hyperlipidemia_status")

## 其它可选变量（4 个：吸烟、饮酒、体力活动、肝毒药物）
other_vars <- c("p20116_i0", "p20117_i0", "p22032_i0", "dili_drug_user")

## 必选固定变量：sex、energy、race
always_on <- c("p31", "energy"
               , "race")

## 两个 EL 膳食评分：二选一
diet_choices <- list(
  Stubbendor = "ELs_Stubbendor",
  Knuppel    = "ELs_Knuppel"
)


## ===== 期望类型（存在则矫正；若已正确可略） ===================
## 这些变量如果存在，会被强制转为 factor
expect_factor <- c(
  "traj_class",
  "AGE", "BMI", "TDI",
  "p31", "p6138_i0", "race",
  "p20116_i0", "p20117_i0", "p22032_i0", "dili_drug_user",
  "diabetes_status", "hypertension_status", "hyperlipidemia_status",
  "metabolic_status"
)

## 这些变量如果存在，会被强制转为 numeric
expect_numeric <- c(
  "p21003_i0", "p21001_i0", "p22189",
  time_var, event_var,
  "ELs_Stubbendor", "ELs_Knuppel"
  ,"energy"
)

## ===== 准备数据：复制一份，做类型和参照矫正 ====================
df <- analysis_df

# 类型矫正
for (v in intersect(expect_factor, names(df))) {
  if (!is.factor(df[[v]])) df[[v]] <- factor(df[[v]])
}
for (v in intersect(expect_numeric, names(df))) {
  if (!is.numeric(df[[v]])) df[[v]] <- suppressWarnings(as.numeric(df[[v]]))
}

# traj_class 参考水平
if (!is.null(traj_ref_level)) {
  if (!is.factor(df$traj_class)) df$traj_class <- factor(df$traj_class)
  if (traj_ref_level %in% levels(df$traj_class)) {
    df$traj_class <- stats::relevel(df$traj_class, ref = traj_ref_level)
  } else {
    warning("指定的 traj_ref_level 不在现有水平中，保持原样。")
  }
}


## ===== 组合枚举：生成所有满足约束的公式 ========================

# 幂集生成工具：返回所有子集（含空集）
powerset <- function(x) {
  out <- list(character(0))
  if (length(x) == 0) return(out)
  for (k in seq_along(x)) {
    cmb <- combn(x, k, simplify = FALSE)
    out <- c(out, cmb)
  }
  out
}

## 代谢相关允许集合：
## 1) 仅 metabolic_status；2) meta_components 的任意子集（含空集）
meta_sets  <- c(list("metabolic_status"), powerset(meta_components))
other_sets <- powerset(other_vars)

age_keys  <- names(age_choices)
bmi_keys  <- names(bmi_choices)
tdi_keys  <- names(tdi_choices)
edu_keys  <- names(edu_choices)
diet_keys <- names(diet_choices)

formula_rows <- list()
row_id <- 0L

for (ak in age_keys) {
  for (bk in bmi_keys) {
    for (tk in tdi_keys) {
      for (ek in edu_keys) {
        for (dk in diet_keys) {        # EL 评分二选一
          for (mset in meta_sets) {
            for (oset in other_sets) {
              
              row_id <- row_id + 1L
              
              covars <- c(
                age_choices[[ak]],
                bmi_choices[[bk]],
                tdi_choices[[tk]],
                edu_choices[[ek]],
                always_on,              # sex + energy + race 必选
                diet_choices[[dk]],     # 一个 EL 评分
                mset,                   # 代谢相关选择
                oset                    # 其它 4 个可选变量的子集
              )
              
              # 便于追踪的标签
              meta_label <- if (length(mset) == 0) {
                "meta:none"
              } else if (identical(mset, c("metabolic_status"))) {
                "meta:agg"
              } else {
                paste0("meta:", paste(mset, collapse = "+"))
              }
              
              other_label <- if (length(oset) == 0) {
                "opt:none"
              } else {
                paste0("opt:", paste(oset, collapse = "+"))
              }
              
              diet_label <- paste0("diet:", diet_choices[[dk]])
              
              f_str <- paste0(
                "Surv(", time_var, ", ", event_var, ") ~ traj_class + ",
                paste(covars, collapse = " + ")
              )
              
              formula_rows[[row_id]] <- data.frame(
                model_id    = row_id,
                formula     = f_str,
                age_choice  = ak,
                bmi_choice  = bk,
                tdi_choice  = tk,
                edu         = ek,
                diet        = diet_label,
                meta        = meta_label,
                others      = other_label,
                covar_count = length(covars),
                stringsAsFactors = FALSE
              )
            }
          }
        }
      }
    }
  }
}

formulas_df <- do.call(rbind, formula_rows)

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
write.csv(formulas_df, file.path(out_dir, "formulas.csv"), row.names = FALSE)
cat(sprintf("已写出 %s 条公式到 %s/formulas.csv\n", nrow(formulas_df), out_dir))

## =====（可选）共同完整样本 =====
if (ph_test_top_k > 0){token_vars <- unique(unlist(strsplit(
  gsub(
    paste0("Surv\\((", time_var, ",\\s*", event_var, ")\\)\\s*~\\s*traj_class\\s*\\+\\s*"),
    "",
    formulas_df$formula
  ),
  "\\s*\\+\\s*"
)))
keep <- unique(c(time_var, event_var, "traj_class", token_vars))

keep <- intersect(keep, names(df))
df_common <- stats::na.omit(df[, keep, drop = FALSE])
cat(sprintf("共同完整样本：%d 行（变量数 %d）\n", nrow(df_common), length(keep)))
}

## ===== 拟合函数 =====
fit_one <- function(row) {
  out <- try({
    fml <- as.formula(row$formula)
    dat <- if (use_common_complete) df_common else df
    
    fit <- coxph(fml, data = dat, ties = "efron",
                 model = TRUE, y = TRUE, x = FALSE, singular.ok = TRUE)
    
    sm <- summary(fit)
    ll <- as.numeric(logLik(fit))
    aic <- AIC(fit)
    bic <- BIC(fit)
    n <- fit$n
    nevent <- fit$nevent
    k <- length(fit$coefficients)
    
    # C-index
    lp <- stats::predict(fit, type = "lp")
    sc <- survival::survConcordance(fit$y ~ lp)
    c_index <- unname(sc$concordance)
    
    # 提取 traj_class 的 HR 与 CI（用 summary(fit)$conf.int 更稳）
    conf_tab <- sm$conf.int
    coef_tab <- sm$coefficients
    rn <- rownames(coef_tab)
    keep_idx <- grep("^traj_class", rn)
    traj_rows <- NULL
    if (length(keep_idx) > 0) {
      rn_keep <- rn[keep_idx]
      traj_rows <- data.frame(
        model_id = row$model_id,
        contrast = rn_keep,
        HR = conf_tab[rn_keep, "exp(coef)"],
        LCL = conf_tab[rn_keep, "lower .95"],
        UCL = conf_tab[rn_keep, "upper .95"],
        p = coef_tab[rn_keep, "Pr(>|z|)"],
        stringsAsFactors = FALSE
      )
    }
    
    list(
      status = "ok",
      model = fit,
      model_summary = data.frame(
        model_id = row$model_id,
        n = n,
        events = nevent,
        k = k,
        logLik = ll,
        AIC = aic,
        BIC = bic,
        C_index = c_index,
        age_choice = row$age_choice,
        bmi_choice = row$bmi_choice,
        tdi_choice = row$tdi_choice,
        edu = row$edu,
        diet = row$diet,
        meta = row$meta,
        others = row$others,
        covar_count = row$covar_count,
        stringsAsFactors = FALSE
      ),
      traj_effects = traj_rows
    )
  }, silent = TRUE)
  
  if (inherits(out, "try-error")) {
    return(list(
      status = "error",
      error_message = as.character(out),
      model_summary = data.frame(
        model_id = row$model_id,
        n = NA, events = NA, k = NA,
        logLik = NA, AIC = NA, BIC = NA, C_index = NA,
        age_choice = row$age_choice,
        bmi_choice = row$bmi_choice,
        tdi_choice = row$tdi_choice,
        edu = row$edu,
        diet = row$diet,
        meta = row$meta,
        others = row$others,
        covar_count = row$covar_count,
        stringsAsFactors = FALSE
      ),
      traj_effects = NULL
    ))
  }
  out
}

## ===== 拟合全部模型（可并行） =====
if (do_parallel) {
  if (!requireNamespace("future.apply", quietly = TRUE)) {
    warning("未安装 future.apply，将改为串行运行。")
    do_parallel <- FALSE
  } else {
    future::plan(future::multisession, workers = workers)
    fit_list <- future.apply::future_lapply(seq_len(nrow(formulas_df)), function(i) {
      fit_one(formulas_df[i, ])
    }, future.seed = TRUE)
    future::plan(future::sequential)
  }
}

if (!do_parallel) {
  fit_list <- lapply(seq_len(nrow(formulas_df)), function(i) {
    if (i %% 100 == 0) cat(sprintf("拟合进度：%d / %d\n", i, nrow(formulas_df)))
    fit_one(formulas_df[i, ])
  })
}

## ===== 汇总结果 =====
model_tbl <- do.call(rbind, lapply(fit_list, `[[`, "model_summary"))
traj_tbl  <- do.call(rbind, lapply(fit_list, `[[`, "traj_effects"))

ord <- order(model_tbl$AIC, na.last = TRUE)
model_tbl <- model_tbl[ord, , drop = FALSE]

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
write.csv(model_tbl, file.path(out_dir, "model_summary.csv"), row.names = FALSE)
if (!is.null(traj_tbl) && nrow(traj_tbl) > 0) {
  traj_tbl$AIC_rank <- match(traj_tbl$model_id, model_tbl$model_id)
  traj_tbl <- traj_tbl[order(traj_tbl$AIC_rank, traj_tbl$model_id, traj_tbl$contrast), ]
  write.csv(traj_tbl[, setdiff(names(traj_tbl), "AIC_rank")],
            file.path(out_dir, "traj_effects.csv"), row.names = FALSE)
}
cat(sprintf("完成：%s/model_summary.csv 与 %s/traj_effects.csv\n", out_dir, out_dir))

## =====（可选）对最优前 K 个模型做 PH 假设检验 =====
if (ph_test_top_k > 0) {
  top_ids <- head(model_tbl$model_id[is.finite(model_tbl$AIC)], ph_test_top_k)
  ph_out <- list()
  for (i in seq_along(fit_list)) {
    obj <- fit_list[[i]]
    if (obj$status == "ok" && obj$model_summary$model_id %in% top_ids) {
      cz <- try(cox.zph(obj$model), silent = TRUE)
      if (!inherits(cz, "try-error")) {
        ph_out[[length(ph_out)+1]] <- data.frame(
          model_id = obj$model_summary$model_id,
          term = rownames(cz$table),
          rho = cz$table[, "rho"],
          chisq = cz$table[, "chisq"],
          p = cz$table[, "p"],
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (length(ph_out)) {
    ph_tbl <- do.call(rbind, ph_out)
    write.csv(ph_tbl, file.path(out_dir, "ph_test_topK.csv"), row.names = FALSE)
    cat(sprintf("PH 检验已输出：%s/ph_test_topK.csv\n", out_dir))
  }
}






















setwd("F:/amino acid analysis/必需氨基酸膳食轨迹/放宽酒精/val_ab_fit4cox")
best_fit <- val_ab_fit4   # 假设 fit4 是你选中的最佳类数

names(best_fit$pprob)
class_assign <- best_fit$pprob %>%
  as.data.frame() %>%
  # pprob 通常有列 "id" (个体ID), "class", "prob", etc.
  # 如果列名不完全一致，可以先查看 names(best_fit$pprob)
  rename(
    eid = eid,
    traj_class = class
  )

# 确保 eid 类型一致
class_assign <- class_assign %>%
  mutate(eid = as.numeric(eid))

# 把轨迹类别合并回你全量的长表（diet_cardio_with_cov）
diet_liver_with_traj <- diet_liver_merged %>%
  mutate(eid = as.numeric(eid)) %>%
  left_join(class_assign %>% select(eid, traj_class),
            by = "eid")

#计算能量摄入平均值

diet_liver_with_traj <- diet_liver_with_traj %>%
  group_by(eid) %>%
  mutate(energy_mean = mean(`208`, na.rm = TRUE),
  )
#添加种族协变量
# 更稳健的首个非缺失工具
first_non_na <- function(x) {
  y <- x[!is.na(x)]
  if (length(y) == 0) NA else y[1]
}

# 1) 在 covmore_data 里做一张 eid -> 种族 的映射，并去重
race_map <- covmore_data %>%
  transmute(eid, race = p21000_i0) %>%
  group_by(eid) %>%
  summarise(race = first_non_na(race), .groups = "drop")   # 每个 eid 一条

# 2) 左连接到 diet_liver_with_traj
diet_liver_with_traj <- diet_liver_with_traj %>%
  left_join(race_map, by = "eid")   # 新增一列 race


#四、合并 traj_class 和协变量
covars_per_person <- diet_liver_with_traj %>%
  mutate(eid = as.character(eid)) %>%
  group_by(eid) %>%
  summarise(
    traj_class   = first_non_na(traj_class),
    p21003_i0    = first_non_na(p21003_i0),   # age (continuous)
    p31          = first_non_na(p31),         # sex (Male/Female)
    p22189       = first_non_na(p22189),      # Townsend deprivation index
    p21001_i0    = first_non_na(p21001_i0),   # BMI
    p6138_i0     = first_non_na(p6138_i0),    # education levels
    p20116_i0    = first_non_na(p20116_i0),   # smoking
    p20117_i0    = first_non_na(p20117_i0),   # alcohol drinking
    p22032_i0    = first_non_na(p22032_i0),   # physical activity
    ELs_Knuppel  =first_non_na(ELs_Knuppel),
    ELs_Stubbendor=first_non_na(ELs_Stubbendor),
    diabetes_status=first_non_na(diabetes_status),
    hypertension_status=first_non_na(hypertension_status),
    hyperlipidemia_status=first_non_na(hyperlipidemia_status),
    metabolic_status=first_non_na(metabolic_status),
    dili_drug_user=first_non_na(dili_drug_user),
    SBP_mean     = first_non_na(SBP_mean),
    DBP_mean     =first_non_na(DBP_mean),
    AGE         =first_non_na( AGE),
    BMI         =first_non_na(BMI),
    TDI         =first_non_na(TDI), 
    energy     =first_non_na(energy_mean),
    race      =first_non_na(race),
    .groups = "drop"
  )
#五、拼出 Cox 的最终分析数据集
analysis_df <- surv_data %>%
  mutate(eid = as.character(eid)) %>%
  inner_join(covars_per_person, by = "eid") %>%
  mutate(
    # 因子化分组变量，以便 Cox 模型估计各类别HR
    traj_class = factor(traj_class),
    # 选一个参考组，比如 class1 当参考（你可以换成你想的类）
    traj_class = relevel(traj_class, ref = levels(traj_class)[2]),
    
    p31        = factor(p31),        # sex
    p6138_i0   = factor(p6138_i0),   # education
    p20116_i0  = factor(p20116_i0),  # smoking
    p20117_i0  = factor(p20117_i0),  # alcohol
    p22032_i0  = factor(p22032_i0),   # physical activity
    race       = factor(race),
    diabetes_status= factor(diabetes_status),
    hypertension_status=factor(hypertension_status),
    hyperlipidemia_status=factor(hyperlipidemia_status),
    metabolic_status=factor(metabolic_status),
    dili_drug_user=factor(dili_drug_user),
    AGE = factor(AGE),
    BMI =factor(BMI),
    TDI =factor(TDI)
    
    # 其余连续变量就保持数值型：年龄p21003_i0、Townsend p22189、BMI p21001_i0
  )

library(survival)
options(stringsAsFactors = FALSE)
analysis_df$traj_class <- relevel(factor(analysis_df$traj_class), ref = "2")

stopifnot(exists("analysis_df"))          # 你的分析数据集
traj_ref_level    <- "1"                  # traj_class 参考组；若为 NULL 则不改
out_dir           <- "cox_batch_outputs"  # 输出目录
use_common_complete <- FALSE              # 是否启用“共同完整样本”拟合
do_parallel       <- FALSE                # 是否启用并行
workers           <- max(1, parallel::detectCores() - 1)
ph_test_top_k     <- 0                    # 对 AIC 最小的前 K 个模型做 cox.zph，0 表示不做

## 生存时间与结局变量名（你的数据里是这两个）
time_var  <- "time_years"
event_var <- "event_status"

## ---- 协变量分组（已经按你的约束设定） ----
## 年龄：必选，连续或分型二选一
age_choices <- list(
  cont = "p21003_i0",
  cat  = "AGE"
)

## BMI：可以不进；若进，只能选连续或分型之一
bmi_choices <- list(
  none = character(0),
  cont = "p21001_i0",
  cat  = "BMI"
)

## TDI：必选，连续或分型二选一
tdi_choices <- list(
  cont = "p22189",
  cat  = "TDI"
)

## 教育：必选（此处只有 1 种形式）
edu_choices <- list(
  cont = "p6138_i0"
)

## 代谢相关：metabolic_status 与 3 个单独变量互斥
meta_components <- c("diabetes_status",
                     "hypertension_status",
                     "hyperlipidemia_status")

## 其它可选变量（4 个：吸烟、饮酒、体力活动、肝毒药物）
other_vars <- c("p20116_i0", "p20117_i0", "p22032_i0", "dili_drug_user")

## 必选固定变量：sex、energy、race
always_on <- c("p31", "energy"
               , "race")

## 两个 EL 膳食评分：二选一
diet_choices <- list(
  Stubbendor = "ELs_Stubbendor",
  Knuppel    = "ELs_Knuppel"
)


## ===== 期望类型（存在则矫正；若已正确可略） ===================
## 这些变量如果存在，会被强制转为 factor
expect_factor <- c(
  "traj_class",
  "AGE", "BMI", "TDI",
  "p31", "p6138_i0", "race",
  "p20116_i0", "p20117_i0", "p22032_i0", "dili_drug_user",
  "diabetes_status", "hypertension_status", "hyperlipidemia_status",
  "metabolic_status"
)

## 这些变量如果存在，会被强制转为 numeric
expect_numeric <- c(
  "p21003_i0", "p21001_i0", "p22189",
  time_var, event_var,
  "ELs_Stubbendor", "ELs_Knuppel"
  ,"energy"
)

## ===== 准备数据：复制一份，做类型和参照矫正 ====================
df <- analysis_df

# 类型矫正
for (v in intersect(expect_factor, names(df))) {
  if (!is.factor(df[[v]])) df[[v]] <- factor(df[[v]])
}
for (v in intersect(expect_numeric, names(df))) {
  if (!is.numeric(df[[v]])) df[[v]] <- suppressWarnings(as.numeric(df[[v]]))
}

# traj_class 参考水平
if (!is.null(traj_ref_level)) {
  if (!is.factor(df$traj_class)) df$traj_class <- factor(df$traj_class)
  if (traj_ref_level %in% levels(df$traj_class)) {
    df$traj_class <- stats::relevel(df$traj_class, ref = traj_ref_level)
  } else {
    warning("指定的 traj_ref_level 不在现有水平中，保持原样。")
  }
}


## ===== 组合枚举：生成所有满足约束的公式 ========================

# 幂集生成工具：返回所有子集（含空集）
powerset <- function(x) {
  out <- list(character(0))
  if (length(x) == 0) return(out)
  for (k in seq_along(x)) {
    cmb <- combn(x, k, simplify = FALSE)
    out <- c(out, cmb)
  }
  out
}

## 代谢相关允许集合：
## 1) 仅 metabolic_status；2) meta_components 的任意子集（含空集）
meta_sets  <- c(list("metabolic_status"), powerset(meta_components))
other_sets <- powerset(other_vars)

age_keys  <- names(age_choices)
bmi_keys  <- names(bmi_choices)
tdi_keys  <- names(tdi_choices)
edu_keys  <- names(edu_choices)
diet_keys <- names(diet_choices)

formula_rows <- list()
row_id <- 0L

for (ak in age_keys) {
  for (bk in bmi_keys) {
    for (tk in tdi_keys) {
      for (ek in edu_keys) {
        for (dk in diet_keys) {        # EL 评分二选一
          for (mset in meta_sets) {
            for (oset in other_sets) {
              
              row_id <- row_id + 1L
              
              covars <- c(
                age_choices[[ak]],
                bmi_choices[[bk]],
                tdi_choices[[tk]],
                edu_choices[[ek]],
                always_on,              # sex + energy + race 必选
                diet_choices[[dk]],     # 一个 EL 评分
                mset,                   # 代谢相关选择
                oset                    # 其它 4 个可选变量的子集
              )
              
              # 便于追踪的标签
              meta_label <- if (length(mset) == 0) {
                "meta:none"
              } else if (identical(mset, c("metabolic_status"))) {
                "meta:agg"
              } else {
                paste0("meta:", paste(mset, collapse = "+"))
              }
              
              other_label <- if (length(oset) == 0) {
                "opt:none"
              } else {
                paste0("opt:", paste(oset, collapse = "+"))
              }
              
              diet_label <- paste0("diet:", diet_choices[[dk]])
              
              f_str <- paste0(
                "Surv(", time_var, ", ", event_var, ") ~ traj_class + ",
                paste(covars, collapse = " + ")
              )
              
              formula_rows[[row_id]] <- data.frame(
                model_id    = row_id,
                formula     = f_str,
                age_choice  = ak,
                bmi_choice  = bk,
                tdi_choice  = tk,
                edu         = ek,
                diet        = diet_label,
                meta        = meta_label,
                others      = other_label,
                covar_count = length(covars),
                stringsAsFactors = FALSE
              )
            }
          }
        }
      }
    }
  }
}

formulas_df <- do.call(rbind, formula_rows)

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
write.csv(formulas_df, file.path(out_dir, "formulas.csv"), row.names = FALSE)
cat(sprintf("已写出 %s 条公式到 %s/formulas.csv\n", nrow(formulas_df), out_dir))

## =====（可选）共同完整样本 =====
if (ph_test_top_k > 0){token_vars <- unique(unlist(strsplit(
  gsub(
    paste0("Surv\\((", time_var, ",\\s*", event_var, ")\\)\\s*~\\s*traj_class\\s*\\+\\s*"),
    "",
    formulas_df$formula
  ),
  "\\s*\\+\\s*"
)))
keep <- unique(c(time_var, event_var, "traj_class", token_vars))

keep <- intersect(keep, names(df))
df_common <- stats::na.omit(df[, keep, drop = FALSE])
cat(sprintf("共同完整样本：%d 行（变量数 %d）\n", nrow(df_common), length(keep)))
}

## ===== 拟合函数 =====
fit_one <- function(row) {
  out <- try({
    fml <- as.formula(row$formula)
    dat <- if (use_common_complete) df_common else df
    
    fit <- coxph(fml, data = dat, ties = "efron",
                 model = TRUE, y = TRUE, x = FALSE, singular.ok = TRUE)
    
    sm <- summary(fit)
    ll <- as.numeric(logLik(fit))
    aic <- AIC(fit)
    bic <- BIC(fit)
    n <- fit$n
    nevent <- fit$nevent
    k <- length(fit$coefficients)
    
    # C-index
    lp <- stats::predict(fit, type = "lp")
    sc <- survival::survConcordance(fit$y ~ lp)
    c_index <- unname(sc$concordance)
    
    # 提取 traj_class 的 HR 与 CI（用 summary(fit)$conf.int 更稳）
    conf_tab <- sm$conf.int
    coef_tab <- sm$coefficients
    rn <- rownames(coef_tab)
    keep_idx <- grep("^traj_class", rn)
    traj_rows <- NULL
    if (length(keep_idx) > 0) {
      rn_keep <- rn[keep_idx]
      traj_rows <- data.frame(
        model_id = row$model_id,
        contrast = rn_keep,
        HR = conf_tab[rn_keep, "exp(coef)"],
        LCL = conf_tab[rn_keep, "lower .95"],
        UCL = conf_tab[rn_keep, "upper .95"],
        p = coef_tab[rn_keep, "Pr(>|z|)"],
        stringsAsFactors = FALSE
      )
    }
    
    list(
      status = "ok",
      model = fit,
      model_summary = data.frame(
        model_id = row$model_id,
        n = n,
        events = nevent,
        k = k,
        logLik = ll,
        AIC = aic,
        BIC = bic,
        C_index = c_index,
        age_choice = row$age_choice,
        bmi_choice = row$bmi_choice,
        tdi_choice = row$tdi_choice,
        edu = row$edu,
        diet = row$diet,
        meta = row$meta,
        others = row$others,
        covar_count = row$covar_count,
        stringsAsFactors = FALSE
      ),
      traj_effects = traj_rows
    )
  }, silent = TRUE)
  
  if (inherits(out, "try-error")) {
    return(list(
      status = "error",
      error_message = as.character(out),
      model_summary = data.frame(
        model_id = row$model_id,
        n = NA, events = NA, k = NA,
        logLik = NA, AIC = NA, BIC = NA, C_index = NA,
        age_choice = row$age_choice,
        bmi_choice = row$bmi_choice,
        tdi_choice = row$tdi_choice,
        edu = row$edu,
        diet = row$diet,
        meta = row$meta,
        others = row$others,
        covar_count = row$covar_count,
        stringsAsFactors = FALSE
      ),
      traj_effects = NULL
    ))
  }
  out
}

## ===== 拟合全部模型（可并行） =====
if (do_parallel) {
  if (!requireNamespace("future.apply", quietly = TRUE)) {
    warning("未安装 future.apply，将改为串行运行。")
    do_parallel <- FALSE
  } else {
    future::plan(future::multisession, workers = workers)
    fit_list <- future.apply::future_lapply(seq_len(nrow(formulas_df)), function(i) {
      fit_one(formulas_df[i, ])
    }, future.seed = TRUE)
    future::plan(future::sequential)
  }
}

if (!do_parallel) {
  fit_list <- lapply(seq_len(nrow(formulas_df)), function(i) {
    if (i %% 100 == 0) cat(sprintf("拟合进度：%d / %d\n", i, nrow(formulas_df)))
    fit_one(formulas_df[i, ])
  })
}

## ===== 汇总结果 =====
model_tbl <- do.call(rbind, lapply(fit_list, `[[`, "model_summary"))
traj_tbl  <- do.call(rbind, lapply(fit_list, `[[`, "traj_effects"))

ord <- order(model_tbl$AIC, na.last = TRUE)
model_tbl <- model_tbl[ord, , drop = FALSE]

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
write.csv(model_tbl, file.path(out_dir, "model_summary.csv"), row.names = FALSE)
if (!is.null(traj_tbl) && nrow(traj_tbl) > 0) {
  traj_tbl$AIC_rank <- match(traj_tbl$model_id, model_tbl$model_id)
  traj_tbl <- traj_tbl[order(traj_tbl$AIC_rank, traj_tbl$model_id, traj_tbl$contrast), ]
  write.csv(traj_tbl[, setdiff(names(traj_tbl), "AIC_rank")],
            file.path(out_dir, "traj_effects.csv"), row.names = FALSE)
}
cat(sprintf("完成：%s/model_summary.csv 与 %s/traj_effects.csv\n", out_dir, out_dir))

## =====（可选）对最优前 K 个模型做 PH 假设检验 =====
if (ph_test_top_k > 0) {
  top_ids <- head(model_tbl$model_id[is.finite(model_tbl$AIC)], ph_test_top_k)
  ph_out <- list()
  for (i in seq_along(fit_list)) {
    obj <- fit_list[[i]]
    if (obj$status == "ok" && obj$model_summary$model_id %in% top_ids) {
      cz <- try(cox.zph(obj$model), silent = TRUE)
      if (!inherits(cz, "try-error")) {
        ph_out[[length(ph_out)+1]] <- data.frame(
          model_id = obj$model_summary$model_id,
          term = rownames(cz$table),
          rho = cz$table[, "rho"],
          chisq = cz$table[, "chisq"],
          p = cz$table[, "p"],
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (length(ph_out)) {
    ph_tbl <- do.call(rbind, ph_out)
    write.csv(ph_tbl, file.path(out_dir, "ph_test_topK.csv"), row.names = FALSE)
    cat(sprintf("PH 检验已输出：%s/ph_test_topK.csv\n", out_dir))
  }
}



















setwd("F:/amino acid analysis/必需氨基酸膳食轨迹/放宽酒精/his_ab_fit4cox")
best_fit <- his_ab_fit4   # 假设 fit4 是你选中的最佳类数

names(best_fit$pprob)
class_assign <- best_fit$pprob %>%
  as.data.frame() %>%
  # pprob 通常有列 "id" (个体ID), "class", "prob", etc.
  # 如果列名不完全一致，可以先查看 names(best_fit$pprob)
  rename(
    eid = eid,
    traj_class = class
  )

# 确保 eid 类型一致
class_assign <- class_assign %>%
  mutate(eid = as.numeric(eid))

# 把轨迹类别合并回你全量的长表（diet_cardio_with_cov）
diet_liver_with_traj <- diet_liver_merged %>%
  mutate(eid = as.numeric(eid)) %>%
  left_join(class_assign %>% select(eid, traj_class),
            by = "eid")

#计算能量摄入平均值

diet_liver_with_traj <- diet_liver_with_traj %>%
  group_by(eid) %>%
  mutate(energy_mean = mean(`208`, na.rm = TRUE),
  )
#添加种族协变量
# 更稳健的首个非缺失工具
first_non_na <- function(x) {
  y <- x[!is.na(x)]
  if (length(y) == 0) NA else y[1]
}

# 1) 在 covmore_data 里做一张 eid -> 种族 的映射，并去重
race_map <- covmore_data %>%
  transmute(eid, race = p21000_i0) %>%
  group_by(eid) %>%
  summarise(race = first_non_na(race), .groups = "drop")   # 每个 eid 一条

# 2) 左连接到 diet_liver_with_traj
diet_liver_with_traj <- diet_liver_with_traj %>%
  left_join(race_map, by = "eid")   # 新增一列 race


#四、合并 traj_class 和协变量
covars_per_person <- diet_liver_with_traj %>%
  mutate(eid = as.character(eid)) %>%
  group_by(eid) %>%
  summarise(
    traj_class   = first_non_na(traj_class),
    p21003_i0    = first_non_na(p21003_i0),   # age (continuous)
    p31          = first_non_na(p31),         # sex (Male/Female)
    p22189       = first_non_na(p22189),      # Townsend deprivation index
    p21001_i0    = first_non_na(p21001_i0),   # BMI
    p6138_i0     = first_non_na(p6138_i0),    # education levels
    p20116_i0    = first_non_na(p20116_i0),   # smoking
    p20117_i0    = first_non_na(p20117_i0),   # alcohol drinking
    p22032_i0    = first_non_na(p22032_i0),   # physical activity
    ELs_Knuppel  =first_non_na(ELs_Knuppel),
    ELs_Stubbendor=first_non_na(ELs_Stubbendor),
    diabetes_status=first_non_na(diabetes_status),
    hypertension_status=first_non_na(hypertension_status),
    hyperlipidemia_status=first_non_na(hyperlipidemia_status),
    metabolic_status=first_non_na(metabolic_status),
    dili_drug_user=first_non_na(dili_drug_user),
    SBP_mean     = first_non_na(SBP_mean),
    DBP_mean     =first_non_na(DBP_mean),
    AGE         =first_non_na( AGE),
    BMI         =first_non_na(BMI),
    TDI         =first_non_na(TDI), 
    energy     =first_non_na(energy_mean),
    race      =first_non_na(race),
    .groups = "drop"
  )
#五、拼出 Cox 的最终分析数据集
analysis_df <- surv_data %>%
  mutate(eid = as.character(eid)) %>%
  inner_join(covars_per_person, by = "eid") %>%
  mutate(
    # 因子化分组变量，以便 Cox 模型估计各类别HR
    traj_class = factor(traj_class),
    # 选一个参考组，比如 class1 当参考（你可以换成你想的类）
    traj_class = relevel(traj_class, ref = levels(traj_class)[2]),
    
    p31        = factor(p31),        # sex
    p6138_i0   = factor(p6138_i0),   # education
    p20116_i0  = factor(p20116_i0),  # smoking
    p20117_i0  = factor(p20117_i0),  # alcohol
    p22032_i0  = factor(p22032_i0),   # physical activity
    race       = factor(race),
    diabetes_status= factor(diabetes_status),
    hypertension_status=factor(hypertension_status),
    hyperlipidemia_status=factor(hyperlipidemia_status),
    metabolic_status=factor(metabolic_status),
    dili_drug_user=factor(dili_drug_user),
    AGE = factor(AGE),
    BMI =factor(BMI),
    TDI =factor(TDI)
    
    # 其余连续变量就保持数值型：年龄p21003_i0、Townsend p22189、BMI p21001_i0
  )

library(survival)
options(stringsAsFactors = FALSE)
analysis_df$traj_class <- relevel(factor(analysis_df$traj_class), ref = "1")

stopifnot(exists("analysis_df"))          # 你的分析数据集
traj_ref_level    <- "1"                  # traj_class 参考组；若为 NULL 则不改
out_dir           <- "cox_batch_outputs"  # 输出目录
use_common_complete <- FALSE              # 是否启用“共同完整样本”拟合
do_parallel       <- FALSE                # 是否启用并行
workers           <- max(1, parallel::detectCores() - 1)
ph_test_top_k     <- 0                    # 对 AIC 最小的前 K 个模型做 cox.zph，0 表示不做

## 生存时间与结局变量名（你的数据里是这两个）
time_var  <- "time_years"
event_var <- "event_status"

## ---- 协变量分组（已经按你的约束设定） ----
## 年龄：必选，连续或分型二选一
age_choices <- list(
  cont = "p21003_i0",
  cat  = "AGE"
)

## BMI：可以不进；若进，只能选连续或分型之一
bmi_choices <- list(
  none = character(0),
  cont = "p21001_i0",
  cat  = "BMI"
)

## TDI：必选，连续或分型二选一
tdi_choices <- list(
  cont = "p22189",
  cat  = "TDI"
)

## 教育：必选（此处只有 1 种形式）
edu_choices <- list(
  cont = "p6138_i0"
)

## 代谢相关：metabolic_status 与 3 个单独变量互斥
meta_components <- c("diabetes_status",
                     "hypertension_status",
                     "hyperlipidemia_status")

## 其它可选变量（4 个：吸烟、饮酒、体力活动、肝毒药物）
other_vars <- c("p20116_i0", "p20117_i0", "p22032_i0", "dili_drug_user")

## 必选固定变量：sex、energy、race
always_on <- c("p31", "energy"
               , "race")

## 两个 EL 膳食评分：二选一
diet_choices <- list(
  Stubbendor = "ELs_Stubbendor",
  Knuppel    = "ELs_Knuppel"
)


## ===== 期望类型（存在则矫正；若已正确可略） ===================
## 这些变量如果存在，会被强制转为 factor
expect_factor <- c(
  "traj_class",
  "AGE", "BMI", "TDI",
  "p31", "p6138_i0", "race",
  "p20116_i0", "p20117_i0", "p22032_i0", "dili_drug_user",
  "diabetes_status", "hypertension_status", "hyperlipidemia_status",
  "metabolic_status"
)

## 这些变量如果存在，会被强制转为 numeric
expect_numeric <- c(
  "p21003_i0", "p21001_i0", "p22189",
  time_var, event_var,
  "ELs_Stubbendor", "ELs_Knuppel"
  ,"energy"
)

## ===== 准备数据：复制一份，做类型和参照矫正 ====================
df <- analysis_df

# 类型矫正
for (v in intersect(expect_factor, names(df))) {
  if (!is.factor(df[[v]])) df[[v]] <- factor(df[[v]])
}
for (v in intersect(expect_numeric, names(df))) {
  if (!is.numeric(df[[v]])) df[[v]] <- suppressWarnings(as.numeric(df[[v]]))
}

# traj_class 参考水平
if (!is.null(traj_ref_level)) {
  if (!is.factor(df$traj_class)) df$traj_class <- factor(df$traj_class)
  if (traj_ref_level %in% levels(df$traj_class)) {
    df$traj_class <- stats::relevel(df$traj_class, ref = traj_ref_level)
  } else {
    warning("指定的 traj_ref_level 不在现有水平中，保持原样。")
  }
}


## ===== 组合枚举：生成所有满足约束的公式 ========================

# 幂集生成工具：返回所有子集（含空集）
powerset <- function(x) {
  out <- list(character(0))
  if (length(x) == 0) return(out)
  for (k in seq_along(x)) {
    cmb <- combn(x, k, simplify = FALSE)
    out <- c(out, cmb)
  }
  out
}

## 代谢相关允许集合：
## 1) 仅 metabolic_status；2) meta_components 的任意子集（含空集）
meta_sets  <- c(list("metabolic_status"), powerset(meta_components))
other_sets <- powerset(other_vars)

age_keys  <- names(age_choices)
bmi_keys  <- names(bmi_choices)
tdi_keys  <- names(tdi_choices)
edu_keys  <- names(edu_choices)
diet_keys <- names(diet_choices)

formula_rows <- list()
row_id <- 0L

for (ak in age_keys) {
  for (bk in bmi_keys) {
    for (tk in tdi_keys) {
      for (ek in edu_keys) {
        for (dk in diet_keys) {        # EL 评分二选一
          for (mset in meta_sets) {
            for (oset in other_sets) {
              
              row_id <- row_id + 1L
              
              covars <- c(
                age_choices[[ak]],
                bmi_choices[[bk]],
                tdi_choices[[tk]],
                edu_choices[[ek]],
                always_on,              # sex + energy + race 必选
                diet_choices[[dk]],     # 一个 EL 评分
                mset,                   # 代谢相关选择
                oset                    # 其它 4 个可选变量的子集
              )
              
              # 便于追踪的标签
              meta_label <- if (length(mset) == 0) {
                "meta:none"
              } else if (identical(mset, c("metabolic_status"))) {
                "meta:agg"
              } else {
                paste0("meta:", paste(mset, collapse = "+"))
              }
              
              other_label <- if (length(oset) == 0) {
                "opt:none"
              } else {
                paste0("opt:", paste(oset, collapse = "+"))
              }
              
              diet_label <- paste0("diet:", diet_choices[[dk]])
              
              f_str <- paste0(
                "Surv(", time_var, ", ", event_var, ") ~ traj_class + ",
                paste(covars, collapse = " + ")
              )
              
              formula_rows[[row_id]] <- data.frame(
                model_id    = row_id,
                formula     = f_str,
                age_choice  = ak,
                bmi_choice  = bk,
                tdi_choice  = tk,
                edu         = ek,
                diet        = diet_label,
                meta        = meta_label,
                others      = other_label,
                covar_count = length(covars),
                stringsAsFactors = FALSE
              )
            }
          }
        }
      }
    }
  }
}

formulas_df <- do.call(rbind, formula_rows)

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
write.csv(formulas_df, file.path(out_dir, "formulas.csv"), row.names = FALSE)
cat(sprintf("已写出 %s 条公式到 %s/formulas.csv\n", nrow(formulas_df), out_dir))

## =====（可选）共同完整样本 =====
if (ph_test_top_k > 0){token_vars <- unique(unlist(strsplit(
  gsub(
    paste0("Surv\\((", time_var, ",\\s*", event_var, ")\\)\\s*~\\s*traj_class\\s*\\+\\s*"),
    "",
    formulas_df$formula
  ),
  "\\s*\\+\\s*"
)))
keep <- unique(c(time_var, event_var, "traj_class", token_vars))

keep <- intersect(keep, names(df))
df_common <- stats::na.omit(df[, keep, drop = FALSE])
cat(sprintf("共同完整样本：%d 行（变量数 %d）\n", nrow(df_common), length(keep)))
}

## ===== 拟合函数 =====
fit_one <- function(row) {
  out <- try({
    fml <- as.formula(row$formula)
    dat <- if (use_common_complete) df_common else df
    
    fit <- coxph(fml, data = dat, ties = "efron",
                 model = TRUE, y = TRUE, x = FALSE, singular.ok = TRUE)
    
    sm <- summary(fit)
    ll <- as.numeric(logLik(fit))
    aic <- AIC(fit)
    bic <- BIC(fit)
    n <- fit$n
    nevent <- fit$nevent
    k <- length(fit$coefficients)
    
    # C-index
    lp <- stats::predict(fit, type = "lp")
    sc <- survival::survConcordance(fit$y ~ lp)
    c_index <- unname(sc$concordance)
    
    # 提取 traj_class 的 HR 与 CI（用 summary(fit)$conf.int 更稳）
    conf_tab <- sm$conf.int
    coef_tab <- sm$coefficients
    rn <- rownames(coef_tab)
    keep_idx <- grep("^traj_class", rn)
    traj_rows <- NULL
    if (length(keep_idx) > 0) {
      rn_keep <- rn[keep_idx]
      traj_rows <- data.frame(
        model_id = row$model_id,
        contrast = rn_keep,
        HR = conf_tab[rn_keep, "exp(coef)"],
        LCL = conf_tab[rn_keep, "lower .95"],
        UCL = conf_tab[rn_keep, "upper .95"],
        p = coef_tab[rn_keep, "Pr(>|z|)"],
        stringsAsFactors = FALSE
      )
    }
    
    list(
      status = "ok",
      model = fit,
      model_summary = data.frame(
        model_id = row$model_id,
        n = n,
        events = nevent,
        k = k,
        logLik = ll,
        AIC = aic,
        BIC = bic,
        C_index = c_index,
        age_choice = row$age_choice,
        bmi_choice = row$bmi_choice,
        tdi_choice = row$tdi_choice,
        edu = row$edu,
        diet = row$diet,
        meta = row$meta,
        others = row$others,
        covar_count = row$covar_count,
        stringsAsFactors = FALSE
      ),
      traj_effects = traj_rows
    )
  }, silent = TRUE)
  
  if (inherits(out, "try-error")) {
    return(list(
      status = "error",
      error_message = as.character(out),
      model_summary = data.frame(
        model_id = row$model_id,
        n = NA, events = NA, k = NA,
        logLik = NA, AIC = NA, BIC = NA, C_index = NA,
        age_choice = row$age_choice,
        bmi_choice = row$bmi_choice,
        tdi_choice = row$tdi_choice,
        edu = row$edu,
        diet = row$diet,
        meta = row$meta,
        others = row$others,
        covar_count = row$covar_count,
        stringsAsFactors = FALSE
      ),
      traj_effects = NULL
    ))
  }
  out
}

## ===== 拟合全部模型（可并行） =====
if (do_parallel) {
  if (!requireNamespace("future.apply", quietly = TRUE)) {
    warning("未安装 future.apply，将改为串行运行。")
    do_parallel <- FALSE
  } else {
    future::plan(future::multisession, workers = workers)
    fit_list <- future.apply::future_lapply(seq_len(nrow(formulas_df)), function(i) {
      fit_one(formulas_df[i, ])
    }, future.seed = TRUE)
    future::plan(future::sequential)
  }
}

if (!do_parallel) {
  fit_list <- lapply(seq_len(nrow(formulas_df)), function(i) {
    if (i %% 100 == 0) cat(sprintf("拟合进度：%d / %d\n", i, nrow(formulas_df)))
    fit_one(formulas_df[i, ])
  })
}

## ===== 汇总结果 =====
model_tbl <- do.call(rbind, lapply(fit_list, `[[`, "model_summary"))
traj_tbl  <- do.call(rbind, lapply(fit_list, `[[`, "traj_effects"))

ord <- order(model_tbl$AIC, na.last = TRUE)
model_tbl <- model_tbl[ord, , drop = FALSE]

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
write.csv(model_tbl, file.path(out_dir, "model_summary.csv"), row.names = FALSE)
if (!is.null(traj_tbl) && nrow(traj_tbl) > 0) {
  traj_tbl$AIC_rank <- match(traj_tbl$model_id, model_tbl$model_id)
  traj_tbl <- traj_tbl[order(traj_tbl$AIC_rank, traj_tbl$model_id, traj_tbl$contrast), ]
  write.csv(traj_tbl[, setdiff(names(traj_tbl), "AIC_rank")],
            file.path(out_dir, "traj_effects.csv"), row.names = FALSE)
}
cat(sprintf("完成：%s/model_summary.csv 与 %s/traj_effects.csv\n", out_dir, out_dir))

## =====（可选）对最优前 K 个模型做 PH 假设检验 =====
if (ph_test_top_k > 0) {
  top_ids <- head(model_tbl$model_id[is.finite(model_tbl$AIC)], ph_test_top_k)
  ph_out <- list()
  for (i in seq_along(fit_list)) {
    obj <- fit_list[[i]]
    if (obj$status == "ok" && obj$model_summary$model_id %in% top_ids) {
      cz <- try(cox.zph(obj$model), silent = TRUE)
      if (!inherits(cz, "try-error")) {
        ph_out[[length(ph_out)+1]] <- data.frame(
          model_id = obj$model_summary$model_id,
          term = rownames(cz$table),
          rho = cz$table[, "rho"],
          chisq = cz$table[, "chisq"],
          p = cz$table[, "p"],
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (length(ph_out)) {
    ph_tbl <- do.call(rbind, ph_out)
    write.csv(ph_tbl, file.path(out_dir, "ph_test_topK.csv"), row.names = FALSE)
    cat(sprintf("PH 检验已输出：%s/ph_test_topK.csv\n", out_dir))
  }
}