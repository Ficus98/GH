#Figure2
#####################################Dataset1 Confusion matrix and other 
#####################################Confusion matrix
library(ggplot2)
df1 <- read.csv("train10703_bld.csv")
label_map <- c(
  "0" = "Non-glomerular\nhematuria",
  "1" = "Glomerular\nhematuria",
  "2" = "Mixed\nhematuria",
  "3" = "No\nhematuria"
)
df1$RBC.info <- factor(df1$RBC.info, levels = 0:3, labels = label_map)
df1$outcome  <- factor(df1$outcome,  levels = 0:3, labels = label_map)
table_matrix1 <- table(Predicted = df1$RBC.info, Actual = df1$outcome)
df_matrix1 <- as.data.frame(table_matrix1)
df_matrix1$Percent <- df_matrix1$Freq / sum(df_matrix1$Freq) * 100
df_matrix1$TextColor <- ifelse(df_matrix1$Percent > 50, "white", "black")
df_matrix1$Predicted <- factor(df_matrix1$Predicted, levels = rev(label_map))
ggplot(df_matrix1, aes(x = Actual, y = Predicted, fill = Percent)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%d (%.1f%%)", Freq, Percent), color = TextColor), size = 5) +
  scale_x_discrete(position = "top") +
  scale_fill_gradient2(low = "white", mid = "skyblue", high = "blue", midpoint = 20) +
  scale_color_identity() +
  labs(
    x = "Microscopy",
    y = "UF5000",
    fill = "Percentage"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 12, face = "bold",color = "black"),
    axis.text.y = element_text(size = 12, face = "bold",color = "black"),
    axis.title.x = element_text(size = 14, face = "bold",color = "black"),
    axis.title.y = element_text(size = 14, face = "bold",color = "black")
  )
#############################################other
library(dplyr)
library(ggplot2)
df <- read.csv("train10703_bld.csv")
label_map <- c(
  "0" = "Non-glomerular\nhematuria",
  "1" = "Glomerular\nhematuria",
  "2" = "Mixed\nhematuria",
  "3" = "No\nhematuria"
)
df$RBC.info <- factor(df$RBC.info, levels = 0:3, labels = label_map)
df$outcome  <- factor(df$outcome,  levels = 0:3, labels = label_map)
bootstrap_all_metrics <- function(predicted, actual, num_bootstrap = 1000) {
  predicted <- as.character(predicted)
  actual <- as.character(actual)
  
  classes <- levels(factor(actual))
  total_samples <- length(actual)
  metrics_boot <- list()
  
  for (i in 1:num_bootstrap) {
    sample_idx <- sample(1:total_samples, total_samples, replace = TRUE)
    boot_predicted <- predicted[sample_idx]
    boot_actual <- actual[sample_idx]

    table_matrix <- table(Predicted = boot_predicted, Actual = boot_actual)

    f1_list <- numeric(length(classes))
    for (j in seq_along(classes)) {
      class <- classes[j]
      
      TP <- ifelse(class %in% rownames(table_matrix) & class %in% colnames(table_matrix), table_matrix[class, class], 0)
      FP <- ifelse(class %in% rownames(table_matrix), sum(table_matrix[class, ]) - TP, 0)
      FN <- ifelse(class %in% colnames(table_matrix), sum(table_matrix[, class]) - TP, 0)
      TN <- sum(table_matrix) - TP - FP - FN
      
      sensitivity <- ifelse((TP + FN) == 0, NA, TP / (TP + FN))
      specificity <- ifelse((TN + FP) == 0, NA, TN / (TN + FP))
      ppv <- ifelse((TP + FP) == 0, NA, TP / (TP + FP))
      npv <- ifelse((TN + FN) == 0, NA, TN / (TN + FN))
      f1_score <- ifelse((ppv + sensitivity) == 0, NA, 2 * ppv * sensitivity / (ppv + sensitivity))
      
      f1_list[j] <- f1_score

      metrics_boot[[length(metrics_boot) + 1]] <- data.frame(
        Iteration = i,
        Class = class,
        Sensitivity = sensitivity,
        Specificity = specificity,
        PPV = ppv,
        NPV = npv,
        F1_Score = f1_score
      )
    }
    
    overall_accuracy <- sum(diag(table_matrix)) / sum(table_matrix)
    
    metrics_boot[[length(metrics_boot) + 1]] <- data.frame(
      Iteration = i,
      Class = "Overall",
      Sensitivity = NA,
      Specificity = NA,
      PPV = NA,
      NPV = NA,
      F1_Score = mean(f1_list, na.rm = TRUE), # 在此处添加 Macro F1
      Accuracy = overall_accuracy # 只有整体行有准确率
    )
  }
  
  boot_df <- bind_rows(metrics_boot)
  
  return(boot_df)
}

boot_results <- bootstrap_all_metrics(df$RBC.info, df$outcome, num_bootstrap = 1000)

ci_results <- boot_results %>%
  group_by(Class) %>%
  summarise(
    Sensitivity_Mean = mean(Sensitivity, na.rm = TRUE),
    Sensitivity_CI_Lower = quantile(Sensitivity, 0.025, na.rm = TRUE),
    Sensitivity_CI_Upper = quantile(Sensitivity, 0.975, na.rm = TRUE),
    
    Specificity_Mean = mean(Specificity, na.rm = TRUE),
    Specificity_CI_Lower = quantile(Specificity, 0.025, na.rm = TRUE),
    Specificity_CI_Upper = quantile(Specificity, 0.975, na.rm = TRUE),
    
    PPV_Mean = mean(PPV, na.rm = TRUE),
    PPV_CI_Lower = quantile(PPV, 0.025, na.rm = TRUE),
    PPV_CI_Upper = quantile(PPV, 0.975, na.rm = TRUE),
    
    NPV_Mean = mean(NPV, na.rm = TRUE),
    NPV_CI_Lower = quantile(NPV, 0.025, na.rm = TRUE),
    NPV_CI_Upper = quantile(NPV, 0.975, na.rm = TRUE),
    
    F1_Score_Mean = mean(F1_Score, na.rm = TRUE),
    F1_Score_CI_Lower = quantile(F1_Score, 0.025, na.rm = TRUE),
    F1_Score_CI_Upper = quantile(F1_Score, 0.975, na.rm = TRUE),
    
    Accuracy_Mean = mean(Accuracy, na.rm = TRUE),
    Accuracy_CI_Lower = quantile(Accuracy, 0.025, na.rm = TRUE),
    Accuracy_CI_Upper = quantile(Accuracy, 0.975, na.rm = TRUE)
  ) %>%
  ungroup() %>%

  mutate(across(c(Sensitivity_Mean:Accuracy_CI_Upper), ~round(., 2))) %>%

  mutate(Class = factor(Class, levels = c(levels(df$outcome), "Overall"))) %>%
  arrange(Class)

print(ci_results)
write.csv(ci_results,"UFCI1.csv",row.names = FALSE)

############################################Data2 Confusion matrix and other 
############################################Confusion matrix 
df <- read.csv("test1996_bld.csv")
label_map <- c(
  "0" = "Non-glomerular\nhematuria",
  "1" = "Glomerular\nhematuria",
  "2" = "Mixed\nhematuria",
  "3" = "No\nhematuria"
)
df$RBC.info <- factor(df$RBC.info, levels = 0:3, labels = label_map)
df$outcome  <- factor(df$outcome,  levels = 0:3, labels = label_map)
table_matrix <- table(Predicted = df$RBC.info, Actual = df$outcome)
df_matrix <- as.data.frame(table_matrix)

df_matrix$Percent <- df_matrix$Freq / sum(df_matrix$Freq) * 100
df_matrix$TextColor <- ifelse(df_matrix$Percent > 50, "white", "black")
df_matrix$Predicted <- factor(df_matrix$Predicted, levels = rev(label_map))
ggplot(df_matrix, aes(x = Actual, y = Predicted, fill = Percent)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%d (%.1f%%)", Freq, Percent), color = TextColor), size = 5) +
  scale_x_discrete(position = "top") +
  scale_fill_gradient2(low = "white", mid = "plum", high = "purple", midpoint = 20) +
  scale_color_identity() +
  labs(
    x = "Microscopy",
    y = "UF5000",
    fill = "Percentage"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 12, face = "bold",color = "black"),
    axis.text.y = element_text(size = 12, face = "bold",color = "black"),
    axis.title.x = element_text(size = 14, face = "bold",color = "black"),
    axis.title.y = element_text(size = 14, face = "bold",color = "black")
  )
#######################################other
library(dplyr)
library(ggplot2)
df <- read.csv("test1996_bld.csv")
label_map <- c(
  "0" = "Non-glomerular\nhematuria",
  "1" = "Glomerular\nhematuria",
  "2" = "Mixed\nhematuria",
  "3" = "No\nhematuria"
)
df$RBC.info <- factor(df$RBC.info, levels = 0:3, labels = label_map)
df$outcome  <- factor(df$outcome,  levels = 0:3, labels = label_map)
bootstrap_all_metrics <- function(predicted, actual, num_bootstrap = 1000) {
  predicted <- as.character(predicted)
  actual <- as.character(actual)
  
  classes <- levels(factor(actual))
  total_samples <- length(actual)
  metrics_boot <- list()
  
  for (i in 1:num_bootstrap) {

    sample_idx <- sample(1:total_samples, total_samples, replace = TRUE)
    boot_predicted <- predicted[sample_idx]
    boot_actual <- actual[sample_idx]
    
    table_matrix <- table(Predicted = boot_predicted, Actual = boot_actual)
    
    f1_list <- numeric(length(classes))
    for (j in seq_along(classes)) {
      class <- classes[j]
      
      TP <- ifelse(class %in% rownames(table_matrix) & class %in% colnames(table_matrix), table_matrix[class, class], 0)
      FP <- ifelse(class %in% rownames(table_matrix), sum(table_matrix[class, ]) - TP, 0)
      FN <- ifelse(class %in% colnames(table_matrix), sum(table_matrix[, class]) - TP, 0)
      TN <- sum(table_matrix) - TP - FP - FN
      
      sensitivity <- ifelse((TP + FN) == 0, NA, TP / (TP + FN))
      specificity <- ifelse((TN + FP) == 0, NA, TN / (TN + FP))
      ppv <- ifelse((TP + FP) == 0, NA, TP / (TP + FP))
      npv <- ifelse((TN + FN) == 0, NA, TN / (TN + FN))
      f1_score <- ifelse((ppv + sensitivity) == 0, NA, 2 * ppv * sensitivity / (ppv + sensitivity))
      
      f1_list[j] <- f1_score
      
      metrics_boot[[length(metrics_boot) + 1]] <- data.frame(
        Iteration = i,
        Class = class,
        Sensitivity = sensitivity,
        Specificity = specificity,
        PPV = ppv,
        NPV = npv,
        F1_Score = f1_score
      )
    }
    
    overall_accuracy <- sum(diag(table_matrix)) / sum(table_matrix)
    
    metrics_boot[[length(metrics_boot) + 1]] <- data.frame(
      Iteration = i,
      Class = "Overall",
      Sensitivity = NA,
      Specificity = NA,
      PPV = NA,
      NPV = NA,
      F1_Score = mean(f1_list, na.rm = TRUE), 
      Accuracy = overall_accuracy 
    )
  }
  

  boot_df <- bind_rows(metrics_boot)
  
  return(boot_df)
}

boot_results <- bootstrap_all_metrics(df$RBC.info, df$outcome, num_bootstrap = 1000)

ci_results <- boot_results %>%
  group_by(Class) %>%
  summarise(
    Sensitivity_Mean = mean(Sensitivity, na.rm = TRUE),
    Sensitivity_CI_Lower = quantile(Sensitivity, 0.025, na.rm = TRUE),
    Sensitivity_CI_Upper = quantile(Sensitivity, 0.975, na.rm = TRUE),
    
    Specificity_Mean = mean(Specificity, na.rm = TRUE),
    Specificity_CI_Lower = quantile(Specificity, 0.025, na.rm = TRUE),
    Specificity_CI_Upper = quantile(Specificity, 0.975, na.rm = TRUE),
    
    PPV_Mean = mean(PPV, na.rm = TRUE),
    PPV_CI_Lower = quantile(PPV, 0.025, na.rm = TRUE),
    PPV_CI_Upper = quantile(PPV, 0.975, na.rm = TRUE),
    
    NPV_Mean = mean(NPV, na.rm = TRUE),
    NPV_CI_Lower = quantile(NPV, 0.025, na.rm = TRUE),
    NPV_CI_Upper = quantile(NPV, 0.975, na.rm = TRUE),
    
    F1_Score_Mean = mean(F1_Score, na.rm = TRUE),
    F1_Score_CI_Lower = quantile(F1_Score, 0.025, na.rm = TRUE),
    F1_Score_CI_Upper = quantile(F1_Score, 0.975, na.rm = TRUE),
    
    Accuracy_Mean = mean(Accuracy, na.rm = TRUE),
    Accuracy_CI_Lower = quantile(Accuracy, 0.025, na.rm = TRUE),
    Accuracy_CI_Upper = quantile(Accuracy, 0.975, na.rm = TRUE)
  ) %>%
  ungroup() %>%

  mutate(across(c(Sensitivity_Mean:Accuracy_CI_Upper), ~round(., 2))) %>%

  mutate(Class = factor(Class, levels = c(levels(df$outcome), "Overall"))) %>%
  arrange(Class)

print(ci_results)
write.csv(ci_results,"UFCI2.csv",row.names = FALSE)
########################################kappa
library(irr)
df1 <- read.csv("train10703_bld.csv")
kappa_result1 <- kappa2(data.frame(df1$outcome, df1$RBC.info))
print(kappa_result1)
df2 <- read.csv("test1996_bld.csv")
kappa_result2 <- kappa2(data.frame(df2$outcome, df2$RBC.info))
print(kappa_result2)

##################################Dataset1 ROC 
library(pROC)
library(dplyr)
library(ggplot2)

data <- read.csv("train10703_bld.csv")

data$outcome <- as.factor(data$outcome)

actual <- data$outcome
predicted <- data$RBC.info

roc_list <- list()
plot_data <- data.frame()

for (i in seq_along(levels(actual))) {
  class_label <- levels(actual)[i]
  
  binary_labels <- ifelse(actual == class_label, 1, 0)
  binary_preds <- ifelse(predicted == class_label, 1, 0)
  
  roc_obj <- roc(binary_labels, binary_preds)
  roc_list[[i]] <- roc_obj
  
  roc_df <- data.frame(
    fpr = 1 - roc_obj$specificities,
    tpr = roc_obj$sensitivities,
    class = paste0("Class ", i, " (AUC = ", round(auc(roc_obj), 3), ")")
  )
  plot_data <- rbind(plot_data, roc_df)
}

color_values <- c("blue", "red", "green", "purple")


ggplot(plot_data, aes(x = fpr, y = tpr, color = class)) +
  geom_line(linewidth = 1.2) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey") +
  labs(title = "ROC Curve of Dataset 1 (OvR)",
       x = "False Positive Rate",
       y = "True Positive Rate",
       color = "Class (AUC)") +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA),
    panel.background = element_blank(),
    axis.line = element_blank()
  ) +
  scale_color_manual(values = color_values)

########################################### Dataset2 ROC

data_uf_test <- read.csv("test1996_bld.csv")


data_uf_test$outcome <- as.factor(data_uf_test$outcome)


actual <- data_uf_test$outcome
predicted <- data_uf_test$RBC.info


roc_list <- list()
plot_data <- data.frame()

for (i in seq_along(levels(actual))) {
  class_label <- levels(actual)[i]
  

  binary_labels <- ifelse(actual == class_label, 1, 0)
  binary_preds <- ifelse(predicted == class_label, 1, 0)
  

  roc_obj <- roc(binary_labels, binary_preds)
  roc_list[[i]] <- roc_obj
  
  roc_df <- data.frame(
    fpr = 1 - roc_obj$specificities,
    tpr = roc_obj$sensitivities,
    class = paste0("Class ", i, " (AUC = ", round(auc(roc_obj), 3), ")")
  )
  plot_data <- rbind(plot_data, roc_df)
}

color_values <- c("blue", "red", "green", "purple")


ggplot(plot_data, aes(x = fpr, y = tpr, color = class)) +
  geom_line(linewidth = 1.2) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey") +
  labs(title = "ROC Curve of Dataset 2 (OvR)",
       x = "False Positive Rate",
       y = "True Positive Rate",
       color = "Class (AUC)") +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA),
    panel.background = element_blank(),
    axis.line = element_blank()
  ) +
  scale_color_manual(values = color_values)
######################################four methods ROC F1 score
######################################Tiff 500X500 590X430
library(Matrix)
library(pROC)
library(ggplot2)
library(nnet)
library(randomForest)
library(xgboost)
library(lightgbm)
library(dplyr)

set.seed(123)

train_data <- read.csv("train10703_bld.csv", as.is = TRUE, header = TRUE)
test_data  <- read.csv("test1996_bld.csv", as.is = TRUE, header = TRUE)

train_data$outcome <- as.factor(train_data$outcome)
test_data$outcome  <- as.factor(test_data$outcome)

train_idx <- sample(nrow(train_data), 0.7 * nrow(train_data))
train_set <- train_data[train_idx, ]
validate_set <- train_data[-train_idx, ]

features <- c("sex", "age", "pH", "SG", "NIT", "GLU", "PRO", "BIL", "UBG", "KET",
              "LEU", "RBC", "WBC", "EC", "Squa.EC", "CAST", "BACT", "WBC.Clumps",
              "Non.SEC", "Tran.EC", "RTEC", "SRC", "Atyp.C", "Hy.CAST", "Path.CAST",
              "X.TAL", "YLC", "SPERM", "MUCUS", "Cond.", "Osmo.", "SF_TC", "CW_TC",
              "CB_TC", "SF_OTHERS", "CW_OTHERS", "DEBRIS", "Large.RBC", "Small.RBC",
              "NL.RBC", "Lysed.RBC", "SF_FSC_P", "SF_FSC_W", "SF_FLH_P", "SF_FLL_P",
              "SF_SSH_P", "SF_SSL_P", "SF_DSS_P", "CW_FSC_P", "CW_FSC_W", "CW_FLH_P",
              "CW_FLL_P", "CW_SSH_P", "CW_SSL_P", "CW_DSS_P", "CB_FSC_P", "CB_FSC_W",
              "CB_FLH_P", "CB_FLL_P", "CB_SSH_P", "UTI", "bacteria", "RBC.info",
              "RBC.P70Fsc", "RBC.Fsc.DW")

y_train <- train_set$outcome
y_val   <- validate_set$outcome
true_labels <- as.numeric(y_val) - 1  

f1_scores <- list()   

bootstrap_f1 <- function(pred_probs, pred_labels, true_labels, num_class = 4, n_boot = 500, alpha = 0.05) {
  n <- length(true_labels)
  f1_boot <- numeric(n_boot)
  
  for (b in 1:n_boot) {
    idx <- sample(1:n, n, replace = TRUE)
    conf_mat <- table(Predicted = pred_labels[idx], Actual = true_labels[idx])
    f1_list <- numeric(num_class)
    for (i in 0:(num_class - 1)) {
      TP <- conf_mat[i+1, i+1]
      FP <- sum(conf_mat[i+1, ]) - TP
      FN <- sum(conf_mat[, i+1]) - TP
      precision <- ifelse((TP + FP) == 0, 0, TP / (TP + FP))
      recall <- ifelse((TP + FN) == 0, 0, TP / (TP + FN))
      f1 <- ifelse((precision + recall) == 0, 0, 2 * precision * recall / (precision + recall))
      f1_list[i+1] <- f1
    }
    f1_boot[b] <- mean(f1_list)
  }
  quantile(f1_boot, probs = c(alpha/2, 1 - alpha/2))
}


evaluate_model <- function(pred_probs, pred_labels, true_labels, model_name, num_class = 4) {
  class_map <- c("NGH", "GH", "MH", "NH")
  roc_list <- list()
  auc_list <- numeric(num_class)
  auc_ci_list <- list()
  
  for (i in 1:num_class) {
    roc_list[[i]] <- roc(true_labels == (i - 1), pred_probs[, i], ci=TRUE)
    auc_list[i] <- auc(roc_list[[i]])
    auc_ci_list[[i]] <- ci.auc(roc_list[[i]])
  }
  
  # Macro F1
  conf_mat <- table(Predicted = pred_labels, Actual = true_labels)
  f1_list <- numeric(num_class)
  for (i in 0:(num_class - 1)) {
    TP <- conf_mat[i+1, i+1]
    FP <- sum(conf_mat[i+1, ]) - TP
    FN <- sum(conf_mat[, i+1]) - TP
    precision <- ifelse((TP + FP) == 0, 0, TP / (TP + FP))
    recall <- ifelse((TP + FN) == 0, 0, TP / (TP + FN))
    f1 <- ifelse((precision + recall) == 0, 0, 2 * precision * recall / (precision + recall))
    f1_list[i+1] <- f1
  }
  macro_f1 <- mean(f1_list)
  f1_ci <- bootstrap_f1(pred_probs, pred_labels, true_labels, num_class)
  
  f1_scores[[model_name]] <<- list(score = macro_f1, ci = f1_ci)
  
  # 输出
  cat("\n---", model_name, "---\n")
  for (i in 1:num_class) {
    cat(sprintf("%s AUC: %.3f (95%% CI %.3f-%.3f)\n", 
                class_map[i], auc_list[i], auc_ci_list[[i]][1], auc_ci_list[[i]][3]))
  }
  cat(sprintf("Macro F1: %.3f (95%% CI %.3f-%.3f)\n", macro_f1, f1_ci[1], f1_ci[2]))
  
  print(plot_roc_curves(roc_list, model_name, auc_list, auc_ci_list, class_map))
}


plot_roc_curves <- function(roc_list, model_name, auc_list, auc_ci_list, class_map) {
  plot_data <- lapply(1:length(roc_list), function(i) {
    ci <- auc_ci_list[[i]]
    auc_val <- auc_list[i]

    class_label <- sprintf("%s (AUC=%.3f, 95%%CI %.3f-%.3f)", 
                           class_map[i], auc_val, ci[1], ci[3])

    df_main <- data.frame(
      FPR = 1 - roc_list[[i]]$specificities,
      TPR = roc_list[[i]]$sensitivities,
      Class = sprintf("%s (AUC=%.3f, 95%%CI %.3f-%.3f)", class_map[i], auc_val, ci[1], ci[3])
    )
    

    ci_obj <- ci.se(roc_list[[i]], specificities = seq(0, 1, l=50))
    df_ci <- data.frame(
      FPR = 1 - as.numeric(rownames(ci_obj)),
      TPR_lower = ci_obj[,1],
      TPR_upper = ci_obj[,3],
      Class = class_map[i]
    )
    
    list(main=df_main, ci=df_ci)
  })
  
  df_main <- do.call(rbind, lapply(plot_data, `[[`, "main"))
  df_ci   <- do.call(rbind, lapply(plot_data, `[[`, "ci"))
  
  ggplot() +

    geom_ribbon(data=df_ci, aes(x=FPR, ymin=TPR_lower, ymax=TPR_upper, fill=Class), alpha=0.2,show.legend = FALSE) +

    geom_line(data=df_main, aes(x=FPR, y=TPR, color=Class), linewidth=1.2) +
    labs(title = paste("ROC Curve -", model_name),
         x = "False Positive Rate", y = "True Positive Rate") +
    theme_minimal(base_size = 14) +
    theme(
      panel.background = element_rect(fill = "white", color = "black", linewidth = 1),
      plot.background = element_rect(fill = "white", color = "black", linewidth = 1),
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      legend.background = element_rect(fill = "white", color = NA),
      panel.grid = element_blank(),
      legend.position = c(0.65, 0.15),   # 👈 图例位置 (x,y)，数值是图的比例
      legend.title = element_blank(),
      legend.box.background = element_rect(color="black", size=0.5) # 给图例加边框（可选）
    )+geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey")
}


plot_f1_scores <- function(f1_scores) {
  df <- data.frame(
    Model = names(f1_scores),
    F1 = sapply(f1_scores, function(x) x$score),
    LCL = sapply(f1_scores, function(x) x$ci[1]),
    UCL = sapply(f1_scores, function(x) x$ci[2])
  )
  
  ggplot(df, aes(x = Model, y = F1)) +
    geom_point(size = 3, color = "steelblue") +
    geom_errorbar(aes(ymin = LCL, ymax = UCL), width = 0.2, color = "black") +
    geom_text(aes(label = sprintf("%.3f", F1)), vjust = -1, size = 5) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(title = "Macro F1 Score Comparison", y = "Macro F1 (95% CI)", x = "") +
    theme_minimal(base_size = 14) +
    theme(
      panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5)
    )
}

# =========================================================
#  LightGBM
label_numeric <- as.numeric(y_train) - 1
weights <- rep(1, length(label_numeric))
weights[y_train == 0] <- 5
weights[y_train == 2] <- 5

X_train <- as.matrix(train_set[, features])
X_val   <- as.matrix(validate_set[, features])

dtrain <- lgb.Dataset(data = X_train, label = label_numeric, weight = weights)
params <- list(objective = "multiclass", num_class = 4, learning_rate = 0.005, num_leaves = 64, verbosity = -1)
lgb_model <- lgb.train(params = params, data = dtrain, nrounds = 1000)
lgb_pred_probs <- predict(lgb_model, X_val)
lgb_pred_labels <- max.col(matrix(lgb_pred_probs, ncol = 4)) - 1
evaluate_model(matrix(lgb_pred_probs, ncol = 4), lgb_pred_labels, true_labels, "LightGBM")

#  XGBoost
xgb_label <- as.numeric(y_train) - 1
dtrain <- xgb.DMatrix(data = as.matrix(train_set[, features]), label = xgb_label)
dval   <- xgb.DMatrix(data = as.matrix(validate_set[, features]))
params <- list(objective = "multi:softprob", num_class = 4, eta = 0.05, max_depth = 6, eval_metric = "mlogloss")
xgb_model <- xgb.train(params, dtrain, nrounds = 200)
xgb_pred_probs <- predict(xgb_model, dval)
xgb_pred_probs <- matrix(xgb_pred_probs, ncol = 4, byrow = TRUE)
xgb_pred_labels <- max.col(xgb_pred_probs) - 1
evaluate_model(xgb_pred_probs, xgb_pred_labels, true_labels, "XGBoost")

# RF
rf_model <- randomForest(outcome ~ ., data = train_set[, c(features, "outcome")], ntree = 500)
rf_pred_probs <- predict(rf_model, newdata = validate_set[, features], type = "prob")
rf_pred_labels <- as.numeric(predict(rf_model, newdata = validate_set[, features])) - 1
evaluate_model(rf_pred_probs, rf_pred_labels, true_labels, "Random Forest")

# MLR
lr_model <- multinom(outcome ~ ., data = train_set[, c(features, "outcome")])
lr_pred_probs <- predict(lr_model, newdata = validate_set[, features], type = "probs")
lr_pred_labels <- max.col(lr_pred_probs) - 1
evaluate_model(lr_pred_probs, lr_pred_labels, true_labels, "Logistic Regression")

# ------------------- F1 -------------------
plot_f1_scores(f1_scores)
####################################################REF
####################################################REF.RData 680X500
library(lightgbm)
library(ggplot2)
library(pROC)
library(tidyr)
library(readr)
library(dplyr)

set.seed(1234)

train_data <- read.csv("train10703_bld.csv", as.is = TRUE, header = TRUE)
test_data <- read.csv("test1996_bld.csv", as.is = TRUE, header = TRUE)


train_data$outcome <- as.factor(train_data$outcome)
test_data$outcome <- as.factor(test_data$outcome)

train_data <- train_data[order(runif(nrow(train_data))), ]
train_idx <- sample(nrow(train_data), 0.7 * nrow(train_data))
train_set <- train_data[train_idx, ]
validate_set <- train_data[-train_idx, ]

features_all <- c("sex","age","pH","SG","NIT","GLU","PRO","BIL","UBG","KET",
                  "LEU","RBC","WBC","EC","Squa.EC","CAST","BACT","WBC.Clumps",
                  "Non.SEC","Tran.EC","RTEC","SRC","Atyp.C","Hy.CAST","Path.CAST",
                  "X.TAL","YLC","SPERM","MUCUS","Cond.","Osmo.","SF_TC","CW_TC",
                  "CB_TC","SF_OTHERS","CW_OTHERS","DEBRIS","Large.RBC","Small.RBC",
                  "NL.RBC","Lysed.RBC","SF_FSC_P","SF_FSC_W","SF_FLH_P","SF_FLL_P",
                  "SF_SSH_P","SF_SSL_P","SF_DSS_P","CW_FSC_P","CW_FSC_W","CW_FLH_P",
                  "CW_FLL_P","CW_SSH_P","CW_SSL_P","CW_DSS_P","CB_FSC_P","CB_FSC_W",
                  "CB_FLH_P","CB_FLL_P","CB_SSH_P","UTI","bacteria","RBC.info",
                  "RBC.P70Fsc","RBC.Fsc.DW")

label_numeric <- as.numeric(train_set$outcome) - 1
dtrain_full <- lgb.Dataset(
  data = as.matrix(train_set[, features_all]), 
  label = label_numeric,
  weight = ifelse(train_set$outcome %in% c("0","2"), 5, 1)
)

params <- list(
  objective = "multiclass",
  num_class = length(levels(train_set$outcome)),
  learning_rate = 0.005,
  num_leaves = 64,
  verbosity = -1
)

lgb_model_full <- lgb.train(params = params, data = dtrain_full, nrounds = 1000)
importance_df <- lgb.importance(lgb_model_full)
ordered_features <- importance_df$Feature

bootstrap_metric <- function(pred_probs, pred_labels, true_labels, metric="F1", n_boot=100,class_index=NULL){
  n <- length(true_labels)
  boot_vals <- numeric(n_boot)
  
  for(b in 1:n_boot){
    idx <- sample(1:n, n, replace=TRUE)
    if(metric=="F1"){
      conf_mat <- table(Predicted=pred_labels[idx], Actual=true_labels[idx])
      num_class <- nrow(conf_mat)
      f1_list <- numeric(num_class)
      for(i in 1:num_class){
        TP <- conf_mat[i,i]
        FP <- sum(conf_mat[i,]) - TP
        FN <- sum(conf_mat[,i]) - TP
        precision <- ifelse((TP+FP)==0,0,TP/(TP+FP))
        recall <- ifelse((TP+FN)==0,0,TP/(TP+FN))
        f1_list[i] <- ifelse((precision+recall)==0,0,2*precision*recall/(precision+recall))
      }
      if(is.null(class_index)){
        boot_vals[b] <- mean(f1_list)  
      } else {
        boot_vals[b] <- f1_list[class_index]  
      }
      
    } else if(metric=="AUC"){
      num_class <- ncol(pred_probs)
      auc_list <- numeric(num_class)
      for(i in 1:num_class){
        roc_obj <- roc(response = true_labels[idx]==(i-1), predictor = pred_probs[idx,i])
        auc_list[i] <- auc(roc_obj)
      }
      if(is.null(class_index)){
        boot_vals[b] <- mean(auc_list)  
      } else {
        boot_vals[b] <- auc_list[class_index]  
      }
    }
  }
  quantile(boot_vals, probs=c(0.025,0.975))
}

results_list <- list()
features_list <- list()
step_size <- 3
n_steps <- floor(length(ordered_features)/step_size)

for(step in 0:n_steps){
  current_features <- ordered_features[1:max(1,length(ordered_features)-step*step_size)]
  features_list[[step+1]] <- paste(current_features, collapse=", ")
  

  X_train <- as.matrix(train_set[, current_features])
  dtrain <- lgb.Dataset(
    data=X_train,
    label=label_numeric,
    weight=ifelse(train_set$outcome %in% c("0","2"),5,1)
  )
  lgb_model <- lgb.train(params=params, data=dtrain, nrounds=1000)
  
  # 验证
  X_validate <- as.matrix(validate_set[, current_features])
  pred_probs <- predict(lgb_model, X_validate)
  true_labels <- as.numeric(validate_set$outcome)-1
  pred_labels <- max.col(pred_probs)-1
  

  auc_list <- numeric(params$num_class)
  auc_lower <- numeric(params$num_class)
  auc_upper <- numeric(params$num_class)
  for(i in 1:params$num_class){
    roc_obj <- roc(response = true_labels==(i-1), predictor = pred_probs[,i])
    auc_list[i] <- auc(roc_obj)
    ci <- bootstrap_metric(pred_probs, pred_labels, true_labels, "AUC", 100, class_index=i)
    auc_lower[i] <- ci[1]
    auc_upper[i] <- ci[2]
  }
  

  conf_mat <- table(Predicted=pred_labels, Actual=true_labels)
  num_class <- nrow(conf_mat)
  f1_list <- numeric(num_class)
  for(i in 1:num_class){
    TP <- conf_mat[i,i]
    FP <- sum(conf_mat[i,])-TP
    FN <- sum(conf_mat[,i])-TP
    precision <- ifelse((TP+FP)==0,0,TP/(TP+FP))
    recall <- ifelse((TP+FN)==0,0,TP/(TP+FN))
    f1_list[i] <- ifelse((precision+recall)==0,0,2*precision*recall/(precision+recall))
  }
  macro_f1 <- mean(f1_list)
  f1_ci <- bootstrap_metric(pred_probs, pred_labels, true_labels, "F1", 100)
  

  results_list[[step+1]] <- c(
    Remaining_Features = length(current_features),
    AUC_Class1 = auc_list[1], AUC_Class1_Lower = auc_lower[1], AUC_Class1_Upper = auc_upper[1],
    AUC_Class2 = auc_list[2], AUC_Class2_Lower = auc_lower[2], AUC_Class2_Upper = auc_upper[2],
    AUC_Class3 = auc_list[3], AUC_Class3_Lower = auc_lower[3], AUC_Class3_Upper = auc_upper[3],
    AUC_Class4 = auc_list[4], AUC_Class4_Lower = auc_lower[4], AUC_Class4_Upper = auc_upper[4],
    Macro_F1 = macro_f1, F1_Lower = f1_ci[1], F1_Upper = f1_ci[2]
  )

  message(sprintf("Step %d/%d completed. Features used: %d", step, n_steps, length(current_features)))
}
results_df <- as.data.frame(do.call(rbind, results_list))
results_df$Features_Used <- unlist(features_list)
write.csv(results_df, "feature_ablation_results_AUC.csv", row.names = FALSE)


results_df <- read.csv("feature_ablation_results_AUC.csv")


long_auc_values <- results_df %>%
  dplyr::select(Remaining_Features, starts_with("AUC_Class") & !ends_with("_Lower") & !ends_with("_Upper")) %>%
  tidyr::pivot_longer(
    cols = -Remaining_Features,
    names_to = "Metric",
    values_to = "Value"
  )


long_auc_lower <- results_df %>%
  dplyr::select(Remaining_Features, starts_with("AUC_Class") & ends_with("_Lower")) %>%
  tidyr::pivot_longer(
    cols = -Remaining_Features,
    names_to = "Metric",
    values_to = "Lower"
  ) %>%
  dplyr::mutate(Metric = stringr::str_replace(Metric, "_Lower", ""))


long_auc_upper <- results_df %>%
  dplyr::select(Remaining_Features, starts_with("AUC_Class") & ends_with("_Upper")) %>%
  tidyr::pivot_longer(
    cols = -Remaining_Features,
    names_to = "Metric",
    values_to = "Upper"
  ) %>%
  dplyr::mutate(Metric = stringr::str_replace(Metric, "_Upper", ""))


combined_auc <- long_auc_values %>%
  dplyr::left_join(long_auc_lower, by = c("Remaining_Features", "Metric")) %>%
  dplyr::left_join(long_auc_upper, by = c("Remaining_Features", "Metric"))


long_macro <- results_df %>%
  dplyr::select(Remaining_Features, Macro_F1, `F1_Lower.2.5.`, `F1_Upper.97.5.`) %>%
  dplyr::rename(Value = Macro_F1, Lower = "F1_Lower.2.5.", Upper = "F1_Upper.97.5.") %>%
  dplyr::mutate(Metric = "Macro_F1")


combined_long <- dplyr::bind_rows(combined_auc, long_macro)


combined_long <- combined_long %>%
  dplyr::mutate(Metric = dplyr::case_when(
    Metric == "AUC_Class1" ~ "NGH_AUC",
    Metric == "AUC_Class2" ~ "GH_AUC",
    Metric == "AUC_Class3" ~ "MH_AUC",
    Metric == "AUC_Class4" ~ "NH_AUC",
    TRUE ~ Metric
  ))


combined_long$Metric <- factor(
  combined_long$Metric,
  levels = c("NGH_AUC", "GH_AUC", "MH_AUC", "NH_AUC", "Macro_F1")
)

ggplot(combined_long, aes(x = Remaining_Features, y = Value, color = Metric, fill = Metric)) +
  geom_ribbon(aes(ymin = Lower, ymax = Upper), alpha = 0.2) +  # 阴影透明度
  geom_line(size = 1.2) +
  geom_point(size = 2.5) +
  geom_vline(xintercept = 14, linetype = "dashed", color = "black", size = 1) +
  scale_x_reverse(breaks = results_df$Remaining_Features) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.1)) +
  scale_color_manual(values = c(
    "NGH_AUC" = "#1E88E5",
    "GH_AUC"  = "#FFC107",
    "MH_AUC"  = "#43A047",
    "NH_AUC"  = "#8E24AA",
    "Macro_F1" = "#D81B60"
  )) +
  scale_fill_manual(values = c(
    "NGH_AUC" = "#1E88E5",
    "GH_AUC"  = "#FFC107",
    "MH_AUC"  = "#43A047",
    "NH_AUC"  = "#8E24AA",
    "Macro_F1" = "#D81B60"
  )) +
  labs(title = "Macro F1 and AUC with 95% CI vs Remaining Features",
       x = "Number of Remaining Features",
       y = "Score") +
  theme_classic(base_size = 14) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    axis.title = element_text(color = "black"),
    axis.text = element_text(color = "black"),
    plot.title = element_text(size = 15, face = "bold", hjust = 0.5),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 12),
    legend.position = c(0.5, 0.25),
    legend.background = element_rect(fill = "white", color = "black", size = 0.5)
  )
##################################################Figure3
##################################3final
library(lightgbm)
library(ggplot2)
library(pROC)

set.seed(1234)


train_data <- read.csv("train10703_bld.csv", as.is = TRUE, header = TRUE)
test_data <- read.csv("test1996_bld.csv", as.is = TRUE, header = TRUE)

train_data$outcome <- as.factor(train_data$outcome)
test_data$outcome <- as.factor(test_data$outcome)

train_data <- train_data[order(runif(nrow(train_data))), ]


train_idx <- sample(nrow(train_data), 0.7 * nrow(train_data))
train_set <- train_data[train_idx, ]
validate_set <- train_data[-train_idx, ]
features <- c("RBC", "Small.RBC", "SF_FSC_P", "SF_FSC_W", "Cond.",
              "RBC.P70Fsc","RBC.Fsc.DW", "SF_FLH_P", "CB_SSH_P",
              "NL.RBC", "PRO", "Large.RBC", "CW_FLL_P", "SF_FLL_P")

label_numeric <- as.numeric(train_set$outcome) - 1
num_class <- length(levels(train_set$outcome))

weights <- rep(1, nrow(train_set))
weights[train_set$outcome == 0] <- 5
weights[train_set$outcome == 2] <- 5

X_train <- as.matrix(train_set[, features])
dtrain <- lgb.Dataset(data = X_train, label = label_numeric, weight = weights)


param_grid <- expand.grid(
  num_leaves = c(31, 64, 96, 127),
  max_depth = c(5, 7, 9),
  learning_rate = c(0.01, 0.05),
  stringsAsFactors = FALSE
)


cv_results <- list()

for (i in 1:nrow(param_grid)) {
  cat("Running parameter set", i, "of", nrow(param_grid), "\n")
  
  params <- list(
    objective = "multiclass",
    metric = "multi_logloss",  
    num_class = num_class,
    learning_rate = param_grid$learning_rate[i],
    num_leaves = param_grid$num_leaves[i],
    max_depth = param_grid$max_depth[i],

    lambda_l1 = 0.1,
    lambda_l2 = 0.1,

    bagging_fraction = 0.9,
    bagging_freq = 1,
    feature_fraction = 0.9,
    verbosity = -1
  )
  

  cv <- lgb.cv(
    params = params,
    data = dtrain,
    nrounds = 2000,
    nfold = 10,
    stratified = TRUE,
    verbose = -1,
    early_stopping_rounds = 100
  )
  
  best_iter <- cv$best_iter
  best_score <- min(cv$record_evals$valid$multi_logloss$eval[[1]])
  
  cv_results[[i]] <- list(
    params = params,
    best_iter = best_iter,
    best_score = best_score
  )
}


best_idx <- which.min(sapply(cv_results, function(x) x$best_score))
best_result <- cv_results[[best_idx]]

cat("Best Parameters:\n")
print(best_result$params)
cat("Best CV logloss:\n")
print(best_result$best_score)
print(best_result$best_iter)

final_model <- lgb.train(
  params = best_result$params,
  data = dtrain,
  nrounds = best_result$best_iter
)
###############################################validation
########################################
X_validate <- as.matrix(validate_set[, features])
pred_probs <- predict(final_model, X_validate, type = "prob")
true_labels <- as.numeric(validate_set$outcome) - 1
#########################################F1 score
set.seed(123)

pred_labels <- max.col(pred_probs) - 1  

conf_mat <- table(Predicted = pred_labels, Actual = true_labels)

precision_list <- numeric(params$num_class)
recall_list <- numeric(params$num_class)
f1_list <- numeric(params$num_class)

for (i in 0:(params$num_class - 1)) {
  TP <- conf_mat[i+1, i+1]
  FP <- sum(conf_mat[i+1, ]) - TP
  FN <- sum(conf_mat[, i+1]) - TP
  
  precision <- ifelse((TP + FP) == 0, 0, TP / (TP + FP))
  recall <- ifelse((TP + FN) == 0, 0, TP / (TP + FN))
  f1 <- ifelse((precision + recall) == 0, 0, 2 * precision * recall / (precision + recall))
  
  precision_list[i+1] <- precision
  recall_list[i+1] <- recall
  f1_list[i+1] <- f1
}


macro_f1 <- mean(f1_list)

n_boot <- 1000
alpha <- 0.05


f1_boot_all <- matrix(NA, nrow = n_boot, ncol = params$num_class)

for (b in 1:n_boot) {
  idx <- sample(seq_along(true_labels), replace = TRUE)
  true_boot <- true_labels[idx]
  pred_boot <- pred_labels[idx]
  
  conf_mat_boot <- table(Predicted = pred_boot, Actual = true_boot)
  
  for (i in 0:(params$num_class - 1)) {
    TP <- conf_mat_boot[i+1, i+1]
    FP <- sum(conf_mat_boot[i+1, ]) - TP
    FN <- sum(conf_mat_boot[, i+1]) - TP
    
    precision <- ifelse((TP + FP) == 0, 0, TP / (TP + FP))
    recall <- ifelse((TP + FN) == 0, 0, TP / (TP + FN))
    f1 <- ifelse((precision + recall) == 0, 0, 2 * precision * recall / (precision + recall))
    
    f1_boot_all[b, i+1] <- f1
  }
}


ci_f1_per_class <- apply(f1_boot_all, 2, function(x) {
  quantile(x, probs = c(alpha/2, 1-alpha/2), na.rm = TRUE)
})


macro_f1_boot <- rowMeans(f1_boot_all, na.rm = TRUE)
ci_macro_f1 <- quantile(macro_f1_boot, probs = c(alpha/2, 1-alpha/2), na.rm = TRUE)


cat("Macro F1 Score:", round(macro_f1, 3), "\n")
cat("95% CI (Macro F1):", round(ci_macro_f1[1],3), "-", round(ci_macro_f1[2],3), "\n\n")

for (i in 1:params$num_class) {
  cat("Class", i-1, "F1:", round(f1_list[i], 3),
      " | 95% CI:", round(ci_f1_per_class[1, i], 3), "-", round(ci_f1_per_class[2, i], 3), "\n")
}
#######################################CM\accuracy\kappa

conf_mat_long <- as.data.frame(as.table(conf_mat))


total <- sum(conf_mat_long$Freq)
conf_mat_long$Percent <- round(conf_mat_long$Freq / total * 100, 1)


conf_mat_long$Label <- paste0(conf_mat_long$Freq, " (", conf_mat_long$Percent, "%)")


label_map <- c(
  "0" = "Non-glomerular\nhematuria",
  "1" = "Glomerular\nhematuria",
  "2" = "Mixed\nhematuria",
  "3" = "No\nhematuria"
)


conf_mat_long$Actual <- factor(
  conf_mat_long$Actual,
  levels = rev(c("0", "1", "2", "3")),
  labels = rev(label_map)
)
conf_mat_long$Predicted <- factor(conf_mat_long$Predicted, levels = c("0", "1", "2", "3"), labels = label_map)


ggplot(conf_mat_long, aes(x = Predicted, y = Actual)) +
  geom_tile(aes(fill = Percent), color = "white") +
  geom_text(aes(label = Label), color = "black", size = 5) +
  scale_fill_gradient2(low = "white", mid = "skyblue", high = "blue", midpoint = 25) +
  scale_x_discrete(position = "top") +  # x轴在上方
  theme_minimal() +
  labs(x = "Predicted", y = "Actual") +
  theme(
    axis.text.x = element_text(size = 12, face = "bold",color = "black"),
    axis.text.y = element_text(size = 12, face = "bold",color = "black"), 
    axis.title.x = element_text(size = 14, face = "bold",color = "black"),
    axis.title.y = element_text(size = 14, face = "bold",color = "black")
  )


library(caret)

set.seed(123)
n_boot <- 1000
alpha <- 0.05

acc_boot <- numeric(n_boot)
kappa_boot <- numeric(n_boot)

true_factors <- factor(true_labels, levels = 0:(params$num_class - 1))
pred_factors <- factor(pred_labels, levels = 0:(params$num_class - 1))

for (b in 1:n_boot) {
  idx <- sample(seq_along(true_labels), replace = TRUE)
  true_b <- true_factors[idx]
  pred_b <- pred_factors[idx]
  
  conf_b <- confusionMatrix(pred_b, true_b)
  acc_boot[b] <- conf_b$overall["Accuracy"]
  kappa_boot[b] <- conf_b$overall["Kappa"]
}


ci_acc <- quantile(acc_boot, probs = c(alpha/2, 1-alpha/2), na.rm = TRUE)
ci_kappa <- quantile(kappa_boot, probs = c(alpha/2, 1-alpha/2), na.rm = TRUE)

cat("Accuracy:", round(conf_result$overall["Accuracy"],3),
    "95% CI:", round(ci_acc[1],3), "-", round(ci_acc[2],3), "\n")
cat("Kappa:", round(conf_result$overall["Kappa"],3),
    "95% CI:", round(ci_kappa[1],3), "-", round(ci_kappa[2],3), "\n")
######################################ROC

library(pROC)
library(ggplot2)
library(dplyr)

num_class <- params$num_class
class_map <- c("NGH","GH","MH","NH") 
roc_list <- list()
auc_list <- numeric(num_class)
auc_ci_list <- list()
plot_data_main <- data.frame()
plot_data_ci   <- data.frame()

for (i in 1:num_class) {
  roc_obj <- roc(true_labels == (i-1), pred_probs[, i], ci=TRUE)
  auc_val <- auc(roc_obj)
  auc_ci <- ci.auc(roc_obj)
  

  df_main <- data.frame(
    FPR = 1 - roc_obj$specificities,
    TPR = roc_obj$sensitivities,
    Class = sprintf("%s (AUC=%.3f, 95%%CI %.3f-%.3f)", 
                    class_map[i], auc_val, auc_ci[1], auc_ci[3])
  )

  ci_obj <- ci.se(roc_obj, specificities = seq(0,1,l=50))
  df_ci <- data.frame(
    FPR = 1 - as.numeric(rownames(ci_obj)),
    TPR_lower = ci_obj[,1],
    TPR_upper = ci_obj[,3],
    Class = class_map[i]
  )
  
  plot_data_main <- rbind(plot_data_main, df_main)
  plot_data_ci   <- rbind(plot_data_ci, df_ci)
}
color_values <- c("blue", "red", "green", "purple")

ggplot() +
  geom_ribbon(data=plot_data_ci, aes(x=FPR, ymin=TPR_lower, ymax=TPR_upper, fill=Class), alpha=0.2, show.legend=FALSE) +
  geom_line(data=plot_data_main, aes(x=FPR, y=TPR, color=Class), linewidth=1.2) +
  geom_abline(slope=1, intercept=0, linetype="dashed", color="grey") +
  labs(title="ROC Curves with 95% CI",
       x="False Positive Rate", y="True Positive Rate") +
  scale_color_manual(values=color_values) +
  scale_fill_manual(values=color_values) +
  theme_minimal(base_size=14) +
  theme(
    panel.background = element_rect(fill="white", color="black", linewidth=1),
    panel.grid = element_blank(),
    legend.position=c(0.65,0.25),
    legend.title=element_blank(),
    legend.box.background=element_rect(color="black", size=0.5)
  )

#####################################################other
set.seed(123)

num_class <- params$num_class
n_boot <- 1000    
alpha <- 0.05

results_list <- vector("list", num_class)

for (i in 0:(num_class-1)) {

  binary_true <- ifelse(true_labels == i, 1, 0)
  binary_pred <- ifelse(pred_labels == i, 1, 0)

  TP <- sum(binary_true & binary_pred)
  FP <- sum(!binary_true & binary_pred)
  FN <- sum(binary_true & !binary_pred)
  TN <- sum(!binary_true & !binary_pred)
  
  sensitivity <- ifelse((TP + FN) == 0, NA, TP / (TP + FN))
  specificity <- ifelse((TN + FP) == 0, NA, TN / (TN + FP))
  ppv <- ifelse((TP + FP) == 0, NA, TP / (TP + FP))
  npv <- ifelse((TN + FN) == 0, NA, TN / (TN + FN))

  boot_metrics <- replicate(n_boot, {
    idx <- sample(length(binary_true), replace = TRUE)
    bt <- binary_true[idx]
    bp <- binary_pred[idx]
    
    TPb <- sum(bt & bp)
    FPb <- sum(!bt & bp)
    FNb <- sum(bt & !bp)
    TNb <- sum(!bt & !bp)
    
    c(
      Sens = ifelse((TPb + FNb) == 0, NA, TPb / (TPb + FNb)),
      Spec = ifelse((TNb + FPb) == 0, NA, TNb / (TNb + FPb)),
      PPV  = ifelse((TPb + FPb) == 0, NA, TPb / (TPb + FPb)),
      NPV  = ifelse((TNb + FNb) == 0, NA, TNb / (TNb + FNb))
    )
  })
  
  ci_sens <- quantile(boot_metrics["Sens", ], probs = c(alpha/2, 1-alpha/2), na.rm = TRUE)
  ci_spec <- quantile(boot_metrics["Spec", ], probs = c(alpha/2, 1-alpha/2), na.rm = TRUE)
  ci_ppv  <- quantile(boot_metrics["PPV", ],  probs = c(alpha/2, 1-alpha/2), na.rm = TRUE)
  ci_npv  <- quantile(boot_metrics["NPV", ],  probs = c(alpha/2, 1-alpha/2), na.rm = TRUE)
  
  results_list[[i+1]] <- data.frame(
    Class = paste0("Class ", i),
    TP = TP, FP = FP, FN = FN, TN = TN,
    Sensitivity = sensitivity,
    Sens_LCL = ci_sens[1],
    Sens_UCL = ci_sens[2],
    Specificity = specificity,
    Spec_LCL = ci_spec[1],
    Spec_UCL = ci_spec[2],
    PPV = ppv,
    PPV_LCL = ci_ppv[1],
    PPV_UCL = ci_ppv[2],
    NPV = npv,
    NPV_LCL = ci_npv[1],
    NPV_UCL = ci_npv[2]
  )
}

results_per_class <- do.call(rbind, results_list)
print(results_per_class)
write.csv(results_per_class,"CI-validation.csv",row.names = FALSE)
####################################PRAUC 
library(PRROC)
library(ggplot2)

set.seed(123)
n_boot <- 500      
alpha <- 0.05
color_values <- c("blue", "red", "green", "purple")
class_names <- c("NGH", "GH", "MH", "NH")
pr_plot_data <- data.frame()

for (i in 1:params$num_class) {
  
  scores_pos <- pred_probs[, i][true_labels == (i - 1)]
  scores_neg <- pred_probs[, i][true_labels != (i - 1)]
  

  pr_obj <- pr.curve(scores.class0 = scores_pos, scores.class1 = scores_neg, curve = TRUE)
  pr_auc <- pr_obj$auc.integral
  

  boot_curves <- replicate(n_boot, {

    boot_pos <- sample(scores_pos, length(scores_pos), replace = TRUE)
    boot_neg <- sample(scores_neg, length(scores_neg), replace = TRUE)
    
    prb <- pr.curve(scores.class0 = boot_pos, scores.class1 = boot_neg, curve = TRUE)
    

    approx(prb$curve[,1], prb$curve[,2], xout = seq(0, 1, by = 0.01))$y
  })
  
  recall_vals <- seq(0, 1, by = 0.01)
  precision_mean <- rowMeans(boot_curves, na.rm = TRUE)
  precision_lower <- apply(boot_curves, 1, quantile, probs = alpha/2, na.rm = TRUE)
  precision_upper <- apply(boot_curves, 1, quantile, probs = 1-alpha/2, na.rm = TRUE)
  
  pr_plot_data <- rbind(pr_plot_data, 
                        data.frame(
                          recall = recall_vals,
                          precision = precision_mean,
                          precision_lower = precision_lower,
                          precision_upper = precision_upper,
                          class = paste0(class_names[i], " (PRAUC=", round(pr_auc, 3), ")")
                        ))
}


ggplot(pr_plot_data, aes(x = recall, y = precision, color = class, fill = class)) +
  geom_line(linewidth = 1.2) +
  geom_ribbon(aes(ymin = precision_lower, ymax = precision_upper), alpha = 0.2, color = NA) +
  labs(title = "PR Curves on the Validation Set",
       x = "Recall",
       y = "Precision",
       color = "Class (PRAUC)",
       fill = "Class (PRAUC)") +
  scale_color_manual(values = color_values) +
  scale_fill_manual(values = color_values) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA),
    panel.background = element_blank(),
    legend.position = c(0.4, 0.15),   # (x,y) 相对坐标，范围0-1
    legend.background = element_rect(fill = "white", color = "black"),
    legend.box.background = element_rect(color = "black")
  )
###############################################test
########################################
X_test <- as.matrix(test_data[, features])
pred_probs_test<- predict(final_model, X_test, type = "prob")
true_labels_test <- as.numeric(test_data$outcome) - 1
################################################ F1 score
set.seed(123)


pred_labels_test <- max.col(pred_probs_test) - 1  


conf_mat_test <- table(Predicted = pred_labels_test, Actual = true_labels_test)


precision_list <- numeric(params$num_class)
recall_list <- numeric(params$num_class)
f1_list <- numeric(params$num_class)

for (i in 0:(params$num_class - 1)) {
  TP <- conf_mat_test[i+1, i+1]
  FP <- sum(conf_mat_test[i+1, ]) - TP
  FN <- sum(conf_mat_test[, i+1]) - TP
  
  precision <- ifelse((TP + FP) == 0, 0, TP / (TP + FP))
  recall <- ifelse((TP + FN) == 0, 0, TP / (TP + FN))
  f1 <- ifelse((precision + recall) == 0, 0, 2 * precision * recall / (precision + recall))
  
  precision_list[i+1] <- precision
  recall_list[i+1] <- recall
  f1_list[i+1] <- f1
}


macro_f1_test <- mean(f1_list)


n_boot <- 1000
alpha <- 0.05


f1_boot_all_test <- matrix(NA, nrow = n_boot, ncol = params$num_class)

for (b in 1:n_boot) {
  idx <- sample(seq_along(true_labels_test), replace = TRUE)
  true_boot_test <- true_labels_test[idx]
  pred_boot_test <- pred_labels_test[idx]
  
  conf_mat_boot_test <- table(Predicted = pred_boot_test, Actual = true_boot_test)
  
  for (i in 0:(params$num_class - 1)) {
    TP <- conf_mat_boot_test[i+1, i+1]
    FP <- sum(conf_mat_boot_test[i+1, ]) - TP
    FN <- sum(conf_mat_boot_test[, i+1]) - TP
    
    precision <- ifelse((TP + FP) == 0, 0, TP / (TP + FP))
    recall <- ifelse((TP + FN) == 0, 0, TP / (TP + FN))
    f1 <- ifelse((precision + recall) == 0, 0, 2 * precision * recall / (precision + recall))
    
    f1_boot_all_test[b, i+1] <- f1
  }
}


ci_f1_per_class_test <- apply(f1_boot_all_test, 2, function(x) {
  quantile(x, probs = c(alpha/2, 1-alpha/2), na.rm = TRUE)
})


macro_f1_boot_test <- rowMeans(f1_boot_all_test, na.rm = TRUE)
ci_macro_f1_test <- quantile(macro_f1_boot_test, probs = c(alpha/2, 1-alpha/2), na.rm = TRUE)


cat("Macro F1 Score:", round(macro_f1_test, 3), "\n")
cat("95% CI (Macro F1):", round(ci_macro_f1_test[1],3), "-", round(ci_macro_f1_test[2],3), "\n\n")

for (i in 1:params$num_class) {
  cat("Class", i-1, "F1:", round(f1_list[i], 3),
      " | 95% CI:", round(ci_f1_per_class_test[1, i], 3), "-", round(ci_f1_per_class_test[2, i], 3), "\n")
}
####################################CM\ACCURACY\KAPPA

conf_mat_long_test <- as.data.frame(as.table(conf_mat_test))


total_test <- sum(conf_mat_long_test$Freq)
conf_mat_long_test$Percent <- round(conf_mat_long_test$Freq / total_test * 100, 1)


conf_mat_long_test$Label <- paste0(conf_mat_long_test$Freq, " (", conf_mat_long_test$Percent, "%)")

label_map <- c(
  "0" = "Non-glomerular\nhematuria",
  "1" = "Glomerular\nhematuria",
  "2" = "Mixed\nhematuria",
  "3" = "No\nhematuria"
)


conf_mat_long_test$Actual <- factor(
  conf_mat_long_test$Actual,
  levels = rev(c("0", "1", "2", "3")),
  labels = rev(label_map)
)
conf_mat_long_test$Predicted <- factor(conf_mat_long_test$Predicted, levels = c("0", "1", "2", "3"), labels = label_map)


ggplot(conf_mat_long_test, aes(x = Predicted, y = Actual)) +
  geom_tile(aes(fill = Percent), color = "white") +
  geom_text(aes(label = Label), color = "black", size = 5) +
  scale_fill_gradient2(low = "white", mid = "plum", high = "purple", midpoint = 20) +
  scale_x_discrete(position = "top") +  # x轴在上方
  theme_minimal() +
  labs(x = "Predicted", y = "Actual") +
  theme(
    axis.text.x = element_text(size = 12, face = "bold",color = "black"),
    axis.text.y = element_text(size = 12, face = "bold",color = "black"), 
    axis.text = element_text(size = 12, color = "black"),
    axis.title.x = element_text(size = 14, face = "bold",color = "black"),
    axis.title.y = element_text(size = 14, face = "bold",color = "black")
  )

library(caret)


true_factors_test <- factor(true_labels_test, levels = 0:(params$num_class - 1))
pred_factors_test <- factor(pred_labels_test, levels = 0:(params$num_class - 1))


n_boot <- 1000
accuracy_boot <- numeric(n_boot)
kappa_boot <- numeric(n_boot)
n <- length(true_factors_test)

set.seed(123)
for (i in 1:n_boot) {
  idx <- sample(1:n, n, replace = TRUE)
  cm <- confusionMatrix(pred_factors_test[idx], true_factors_test[idx])
  accuracy_boot[i] <- cm$overall["Accuracy"]
  kappa_boot[i] <- cm$overall["Kappa"]
}


accuracy_ci <- quantile(accuracy_boot, c(0.025, 0.975))
kappa_ci <- quantile(kappa_boot, c(0.025, 0.975))


cat("Accuracy:", round(mean(accuracy_boot),3), 
    " (95% CI ", round(accuracy_ci[1],3), "-", round(accuracy_ci[2],3), ")\n")
cat("Kappa:", round(mean(kappa_boot),3), 
    " (95% CI ", round(kappa_ci[1],3), "-", round(kappa_ci[2],3), ")\n")

##################################ROC

library(pROC)
library(ggplot2)
library(dplyr)

num_class <- params$num_class
class_map <- c("NGH","GH","MH","NH")  
roc_list <- list()
auc_list <- numeric(num_class)
auc_ci_list <- list()
plot_data_main_test <- data.frame()
plot_data_ci_test   <- data.frame()

for (i in 1:num_class) {
  roc_obj_test <- roc(true_labels_test == (i-1), pred_probs_test[, i], ci=TRUE)
  auc_test <- auc(roc_obj_test)
  auc_ci_test <- ci.auc(roc_obj_test)
  

  df_main_test <- data.frame(
    FPR = 1 - roc_obj_test$specificities,
    TPR = roc_obj_test$sensitivities,
    Class = sprintf("%s (AUC=%.3f, 95%%CI %.3f-%.3f)", 
                    class_map[i], auc_test, auc_ci_test[1], auc_ci_test[3])
  )
  

  ci_obj_test <- ci.se(roc_obj_test, specificities = seq(0,1,l=50))
  df_ci_test <- data.frame(
    FPR = 1 - as.numeric(rownames(ci_obj_test)),
    TPR_lower = ci_obj_test[,1],
    TPR_upper = ci_obj_test[,3],
    Class = class_map[i]
  )
  
  plot_data_main_test <- rbind(plot_data_main_test, df_main_test)
  plot_data_ci_test   <- rbind(plot_data_ci_test, df_ci_test)
}
color_values <- c("blue", "red", "green", "purple")

ggplot() +
  geom_ribbon(data=plot_data_ci_test, aes(x=FPR, ymin=TPR_lower, ymax=TPR_upper, fill=Class), alpha=0.2, show.legend=FALSE) +
  geom_line(data=plot_data_main_test, aes(x=FPR, y=TPR, color=Class), linewidth=1.2) +
  geom_abline(slope=1, intercept=0, linetype="dashed", color="grey") +
  labs(title="ROC Curves with 95% CI",
       x="False Positive Rate", y="True Positive Rate") +
  scale_color_manual(values=color_values) +
  scale_fill_manual(values=color_values) +
  theme_minimal(base_size=14) +
  theme(
    panel.background = element_rect(fill="white", color="black", linewidth=1),
    panel.grid = element_blank(),
    legend.position=c(0.65,0.25),
    legend.title=element_blank(),
    legend.box.background=element_rect(color="black", size=0.5)
  )
###################################other

set.seed(123)

num_class <- params$num_class
n_boot <- 1000    
alpha <- 0.05

results_list_test <- vector("list", num_class)
total <- sum(conf_mat_test)

for (i in 0:(num_class - 1)) {
  

  binary_true <- ifelse(true_labels_test == i, 1, 0)
  binary_pred <- ifelse(pred_labels_test == i, 1, 0)
  

  TP <- sum(binary_true & binary_pred)
  FP <- sum(!binary_true & binary_pred)
  FN <- sum(binary_true & !binary_pred)
  TN <- sum(!binary_true & !binary_pred)
  
  sensitivity <- ifelse((TP + FN) == 0, NA, TP / (TP + FN))
  specificity <- ifelse((TN + FP) == 0, NA, TN / (TN + FP))
  ppv <- ifelse((TP + FP) == 0, NA, TP / (TP + FP))
  npv <- ifelse((TN + FN) == 0, NA, TN / (TN + FN))

  boot_metrics <- replicate(n_boot, {
    idx <- sample(length(binary_true), replace = TRUE)
    bt <- binary_true[idx]
    bp <- binary_pred[idx]
    
    TPb <- sum(bt & bp)
    FPb <- sum(!bt & bp)
    FNb <- sum(bt & !bp)
    TNb <- sum(!bt & !bp)
    
    c(
      Sens = ifelse((TPb + FNb) == 0, NA, TPb / (TPb + FNb)),
      Spec = ifelse((TNb + FPb) == 0, NA, TNb / (TNb + FPb)),
      PPV  = ifelse((TPb + FPb) == 0, NA, TPb / (TPb + FPb)),
      NPV  = ifelse((TNb + FNb) == 0, NA, TNb / (TNb + FNb))
    )
  })
  
  ci_sens <- quantile(boot_metrics["Sens", ], probs = c(alpha/2, 1-alpha/2), na.rm = TRUE)
  ci_spec <- quantile(boot_metrics["Spec", ], probs = c(alpha/2, 1-alpha/2), na.rm = TRUE)
  ci_ppv  <- quantile(boot_metrics["PPV",  ], probs = c(alpha/2, 1-alpha/2), na.rm = TRUE)
  ci_npv  <- quantile(boot_metrics["NPV",  ], probs = c(alpha/2, 1-alpha/2), na.rm = TRUE)
  
  results_list_test[[i+1]] <- data.frame(
    Class = paste0("Class ", i),
    TP = TP, FP = FP, FN = FN, TN = TN,
    Sensitivity = sensitivity,
    Sens_LCL = ci_sens[1],
    Sens_UCL = ci_sens[2],
    Specificity = specificity,
    Spec_LCL = ci_spec[1],
    Spec_UCL = ci_spec[2],
    PPV = ppv,
    PPV_LCL = ci_ppv[1],
    PPV_UCL = ci_ppv[2],
    NPV = npv,
    NPV_LCL = ci_npv[1],
    NPV_UCL = ci_npv[2]
  )
}


results_per_class_test <- do.call(rbind, results_list_test)
print(results_per_class_test)
write.csv(results_per_class_test,"CI-testing.csv",row.names = FALSE)
#############################################PRROC
library(PRROC)
library(ggplot2)

set.seed(123)
n_boot <- 500    
alpha <- 0.05
color_values <- c("blue", "red", "green", "purple")
class_names <- c("NGH", "GH", "MH", "NH")
pr_plot_data_test <- data.frame()

for (i in 1:params$num_class) {
  
  scores_pos <- pred_probs_test[, i][true_labels_test == (i - 1)]
  scores_neg <- pred_probs_test[, i][true_labels_test != (i - 1)]
  

  pr_obj <- pr.curve(scores.class0 = scores_pos, scores.class1 = scores_neg, curve = TRUE)
  pr_auc <- pr_obj$auc.integral

  boot_curves <- replicate(n_boot, {

    boot_pos <- sample(scores_pos, length(scores_pos), replace = TRUE)
    boot_neg <- sample(scores_neg, length(scores_neg), replace = TRUE)
    
    prb <- pr.curve(scores.class0 = boot_pos, scores.class1 = boot_neg, curve = TRUE)
    

    approx(prb$curve[,1], prb$curve[,2], xout = seq(0, 1, by = 0.01))$y
  })
  
  recall_vals <- seq(0, 1, by = 0.01)
  precision_mean <- rowMeans(boot_curves, na.rm = TRUE)
  precision_lower <- apply(boot_curves, 1, quantile, probs = alpha/2, na.rm = TRUE)
  precision_upper <- apply(boot_curves, 1, quantile, probs = 1-alpha/2, na.rm = TRUE)
  
  pr_plot_data_test <- rbind(pr_plot_data_test, 
                             data.frame(
                               recall = recall_vals,
                               precision = precision_mean,
                               precision_lower = precision_lower,
                               precision_upper = precision_upper,
                               class = paste0(class_names[i], " (PRAUC=", round(pr_auc, 3), ")")
                             ))
}


ggplot(pr_plot_data_test, aes(x = recall, y = precision, color = class, fill = class)) +
  geom_line(linewidth = 1.2) +
  geom_ribbon(aes(ymin = precision_lower, ymax = precision_upper), alpha = 0.2, color = NA) +
  labs(title = "PR Curves on the Test Set",
       x = "Recall",
       y = "Precision",
       color = "Class (PRAUC)",
       fill = "Class (PRAUC)") +
  scale_color_manual(values = color_values) +
  scale_fill_manual(values = color_values) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA),
    panel.background = element_blank(),
    legend.position = c(0.4, 0.15),   # 调整坐标放在图内
    legend.background = element_rect(fill = "white", color = "black"),
    legend.box.background = element_rect(color = "black"),
  )

#######################################################calib
########################
library(ggplot2)
library(dplyr)
library(ModelMetrics)  # Brier Score

class_map <- c("NGH","GH","MH","NH")
color_values <- c("blue","red","green","purple")

calib_data <- data.frame()
brier_scores <- data.frame(Class = character(), Brier = numeric())

for(i in 1:4){

  binary_true <- ifelse(true_labels_test == (i-1), 1, 0)
  pred_prob_test <- pred_probs_test[, i]
  

  df <- data.frame(prob = pred_prob_test, label = binary_true, Class = class_map[i])
  calib_data <- rbind(calib_data, df)
  

  brier_val <- brier(binary_true, pred_prob_test)
  brier_scores <- rbind(brier_scores, data.frame(Class = class_map[i], Brier = brier_val))
}


print(brier_scores)


ggplot(calib_data, aes(x = prob, y = label, color = Class)) +
  geom_smooth(method = "loess", span = 0.5, se = FALSE, linewidth = 1.2) +
  geom_abline(slope = 1, intercept = 0, linetype="dashed", color="black") +
  scale_color_manual(values = color_values) +
  labs(title = "Smoothed Calibration Curve (LOESS) for Four-Class LightGBM",
       x = "Predicted Probability",
       y = "Observed Proportion") +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "bottom",
    panel.grid = element_blank(),
    panel.background = element_rect(fill="white", color="black", linewidth=1)
  ) + 
  coord_cartesian(xlim = c(0,1), ylim = c(0,1))
###########################################test for two model
################################
data_uf_test <- read.csv("test1996_bld.csv")

data_uf_test$outcome <- as.factor(data_uf_test$outcome)


actual <- data_uf_test$outcome
predicted <- data_uf_test$RBC.info
library(pROC)

classes <- sort(unique(actual))
results <- list()

colnames(pred_probs_test) <- as.character(0:3)

for (cls in classes) {
  message("Comparing Categories ", cls, " vs other")
  

  y_true <- ifelse(actual == cls, 1, 0)
  

  prob_lgb <- pred_probs_test[, as.character(cls)]
  

  prob_uf <- ifelse(predicted == cls, 1, 0)

  roc_lgb <- roc(response = y_true, predictor = prob_lgb, quiet=TRUE)
  roc_uf  <- roc(response = y_true, predictor = prob_uf, quiet=TRUE)
  

  test_res <- roc.test(roc_lgb, roc_uf, method="delong", paired=TRUE)
  
  results[[as.character(cls)]] <- list(
    auc_lgb = as.numeric(auc(roc_lgb)),
    auc_uf  = as.numeric(auc(roc_uf)),
    delta   = as.numeric(auc(roc_lgb) - auc(roc_uf)),
    ci_low  = test_res$conf.int[1],
    ci_high = test_res$conf.int[2],
    p_value = test_res$p.value
  )
}

out <- do.call(rbind, lapply(names(results), function(g){
  data.frame(
    Group   = g,
    AUC_A   = results[[g]]$auc_lgb,
    AUC_B   = results[[g]]$auc_uf,
    Delta   = results[[g]]$delta,
    CI_low  = results[[g]]$ci_low,
    CI_high = results[[g]]$ci_high,
    p_value = results[[g]]$p_value
  )
}))

print(out, digits = 4)

##################################################other test
library(dplyr)
library(caret)
library(DescTools)  # Stuart-Maxwell test

set.seed(1234)

actual <- as.character(actual)
predicted <- as.character(predicted)
pred_lgb_hard <- apply(pred_probs_test, 1, function(x) colnames(pred_probs_test)[which.max(x)])


classes <- sort(unique(actual))
n_boot <- 1000


compute_metrics <- function(y_true, y_pred, classes) {
  cm <- confusionMatrix(factor(y_pred, levels=classes),
                        factor(y_true, levels=classes))
  
  res <- data.frame(
    Class = classes,
    Sensitivity = as.numeric(cm$byClass[,"Sensitivity"]),
    Specificity = as.numeric(cm$byClass[,"Specificity"]),
    Precision   = as.numeric(cm$byClass[,"Precision"])
  )
  
  res$F1 <- 2 * (res$Sensitivity * res$Precision) / (res$Sensitivity + res$Precision)
  

  res$NPV <- numeric(length(classes))
  for(i in 1:length(classes)){
    tp <- sum(y_pred==classes[i] & y_true==classes[i])
    fp <- sum(y_pred==classes[i] & y_true!=classes[i])
    tn <- sum(y_pred!=classes[i] & y_true!=classes[i])
    fn <- sum(y_pred!=classes[i] & y_true==classes[i])
    res$NPV[i] <- tn / (tn + fn)
  }
  
  list(per_class=res,
       overall=data.frame(Accuracy = cm$overall["Accuracy"]))
}


accuracy_table <- table(pred_lgb_hard, predicted)
sm_test <- StuartMaxwellTest(accuracy_table)
cat("Stuart-Maxwell test for overall accuracy:\n")
print(sm_test)


bootstrap_diff_p <- function(y_true, pred1, pred2, classes, n_boot=1000){
  n <- length(y_true)
  diff_list <- replicate(n_boot, {
    idx <- sample(1:n, n, replace=TRUE)
    metrics1 <- compute_metrics(y_true[idx], pred1[idx], classes)$per_class
    metrics2 <- compute_metrics(y_true[idx], pred2[idx], classes)$per_class
    as.matrix(metrics1[,c("Sensitivity","Specificity","F1","Precision","NPV")] - 
                metrics2[,c("Sensitivity","Specificity","F1","Precision","NPV")])
  }, simplify="array")
  
  mean_diff <- apply(diff_list, 1:2, mean)
  ci_lower <- apply(diff_list, 1:2, quantile, probs=0.025)
  ci_upper <- apply(diff_list, 1:2, quantile, probs=0.975)
  

  p_val <- apply(diff_list, 1:2, function(x) {
    p = mean(x > 0)
    2 * min(p, 1-p)
  })
  
  out <- data.frame(
    Class = classes,
    
    Sensitivity_diff = mean_diff[,"Sensitivity"],
    Sensitivity_CI_lower = ci_lower[,"Sensitivity"],
    Sensitivity_CI_upper = ci_upper[,"Sensitivity"],
    Sensitivity_p = p_val[,"Sensitivity"],
    
    Specificity_diff = mean_diff[,"Specificity"],
    Specificity_CI_lower = ci_lower[,"Specificity"],
    Specificity_CI_upper = ci_upper[,"Specificity"],
    Specificity_p = p_val[,"Specificity"],
    
    F1_diff = mean_diff[,"F1"],
    F1_CI_lower = ci_lower[,"F1"],
    F1_CI_upper = ci_upper[,"F1"],
    F1_p = p_val[,"F1"],
    
    PPV_diff = mean_diff[,"Precision"],
    PPV_CI_lower = ci_lower[,"Precision"],
    PPV_CI_upper = ci_upper[,"Precision"],
    PPV_p = p_val[,"Precision"],
    
    NPV_diff = mean_diff[,"NPV"],
    NPV_CI_lower = ci_lower[,"NPV"],
    NPV_CI_upper = ci_upper[,"NPV"],
    NPV_p = p_val[,"NPV"]
  )
  return(out)
}


diff_table_with_p <- bootstrap_diff_p(actual, pred_lgb_hard, predicted, classes, n_boot)


print(diff_table_with_p)
##########################################################SHAP
################################################waterfall and important
library(shapviz)
pred=predict(final_model,X_train)

shap_lgb = shapviz(final_model, X_pred = X_train)
print(shap_lgb)

pdf("waterfall0.pdf",8,5,family = "serif")
sv_waterfall(shap_lgb,row_id = 4)#是train_set的第几行
dev.off()
pdf("waterfall1.pdf",8,5,family = "serif")
sv_waterfall(shap_lgb,row_id = 1)
dev.off()
pdf("waterfall2.pdf",8,5,family = "serif")
sv_waterfall(shap_lgb,row_id = 6)
dev.off()
pdf("waterfall3.pdf",8,5,family = "serif")
sv_waterfall(shap_lgb,row_id = 2)
dev.off()
# force plot
pdf("forceplot.pdf",8,8,family = "serif")
sv_force(shap_lgb,row_id = 2)
dev.off()# SHAP summary plot
#############################################beeswarm plot
# Class 1
sv_importance(shap_lgb$Class_1, kind = "beeswarm") + 
  theme_bw() + 
  ggtitle("SHAP Beeswarm for Class 1") +
  theme(
    plot.title = element_text(size = 20, face = "bold", color = "black", family = "sans"),
    axis.text = element_text(size = 12,  color = "black", family = "sans"),
    axis.title = element_text(size = 12,  color = "black", family = "sans")
  )

# Class 2
sv_importance(shap_lgb$Class_2, kind = "beeswarm") + 
  theme_bw() + 
  ggtitle("SHAP Beeswarm for Class 2") +
  theme(
    plot.title = element_text(size = 20, face = "bold", color = "black", family = "sans"),
    axis.text = element_text(size = 12, color = "black", family = "sans"),
    axis.title = element_text(size = 12, color = "black", family = "sans")
  )

# Class 3
sv_importance(shap_lgb$Class_3, kind = "beeswarm") + 
  theme_bw() + 
  ggtitle("SHAP Beeswarm for Class 3") +
  theme(
    plot.title = element_text(size = 20, face = "bold", color = "black", family = "sans"),
    axis.text = element_text(size = 12, color = "black", family = "sans"),
    axis.title = element_text(size = 12, color = "black", family = "sans")
  )

# Class 4
sv_importance(shap_lgb$Class_4, kind = "beeswarm") + 
  theme_bw() + 
  ggtitle("SHAP Beeswarm for Class 4") +
  theme(
    plot.title = element_text(size = 20, face = "bold", color = "black", family = "sans"),
    axis.text = element_text(size = 12, color = "black", family = "sans"),
    axis.title = element_text(size = 12, color = "black", family = "sans")
  )
pdf("importance_bar.pdf",5,8,family = "serif")
sv_importance(shap_lgb)+theme_bw()
dev.off()
#######################################DCA
library(rmda)

pred_prob <- pred_probs_test[, 2]


actual_binary <- ifelse(test_data$outcome == 1, 1, 0)


dca_df <- data.frame(
  actual = actual_binary,
  prob   = pred_prob
)


dca_result <- decision_curve(actual ~ prob,
                             data = dca_df,
                             family = binomial,
                             thresholds = seq(0, 1, by = 0.01),
                             confidence.intervals = 0.95)


plot_decision_curve(dca_result,
                    curve.names = "LightGBM_GH",
                    xlab = "Threshold Probability",
                    ylab = "Net Benefit",
                    col = "red",
                    lwd = 2)
###################3UF5000 DCA

data<- read.csv("test1996_bld.csv")


data$outcome <- as.factor(data$outcome)


actual <- data$outcome
predicted <- data$RBC.info

actual_binary <- ifelse(actual == 1, 1, 0)
predicted_binary <- ifelse(predicted == 1, 1, 0)
library(rmda)


df <- data.frame(
  actual = actual_binary,
  predicted = predicted_binary  
)
dca_result <- decision_curve(actual ~ predicted,
                             data = df,
                             family = binomial,  
                             thresholds = seq(0, 1, by = 0.01),
                             confidence.intervals = 0.95)
plot_decision_curve(dca_result,
                    curve.names = "UF5000_GH",
                    xlab = "Threshold Probability",
                    ylab = "Net Benefit",
                    col = "blue",
                    lwd = 2)

####################################################kappa test
########

library(caret)

pred_factors_uf <- factor(df2$RBC.info, levels = 0:(params$num_class - 1))

kappa_boot_uf <- numeric(n_boot)
set.seed(1234)
for (i in 1:n_boot){
  idx <- sample(1:n, n, replace = TRUE)
  cm <- confusionMatrix(pred_factors_uf[idx], true_factors_test[idx])
  kappa_boot_uf[i] <- cm$overall["Kappa"]
}

delta_kappa <- kappa_boot - kappa_boot_uf


mean_delta <- mean(delta_kappa)


ci_delta <- quantile(delta_kappa, c(0.025, 0.975))


p_delta <- mean(delta_kappa <= 0)  
p_delta <- 2 * min(p_delta, 1 - p_delta)

cat("Delta Kappa (A - B):", round(mean_delta,3), 
    " (95% CI ", round(ci_delta[1],3), "-", round(ci_delta[2],3), 
    "), p =", signif(p_delta,3), "\n")


