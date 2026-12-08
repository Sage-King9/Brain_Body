
library(R.matlab)
library(lme4)
library(mediation)

# ============================================================
# 1.read data
# ============================================================

setwd("D:/1Data/lung_brain/data/PLS_results/246roi/New_del_37/Mediation/DTI")

input_file <- "DTI_lower_corrected.mat"

result_med <- readMat(input_file)
results <- result_med$Result.med

n_fields <- dim(results)[1]
n <- dim(results)[3]

stopifnot(
  length(dim(results)) == 3,
  dim(results)[2] == 1,
  n_fields %in% c(14, 15),
  length(results) == n_fields * n
)

cat("Fields per record:", n_fields, "\n")
cat("Number of records:", n, "\n")


result_data <- data.frame(
  Type = character(n),
  Taxaind = integer(n),
  Cogind = integer(n),
  Regionind = integer(n),
  MatFileName = character(n),
  
  Pval_mediate = rep(NA_real_, n),
  Pval_direct = rep(NA_real_, n),
  Med = rep(NA_real_, n),
  
  Pval_mediate_inverse = rep(NA_real_, n),
  Pval_direct_inverse = rep(NA_real_, n),
  Inv_Med = rep(NA_real_, n),
  
  Qval_mediate = rep(NA_real_, n),
  Qval_mediate_inverse = rep(NA_real_, n),
  
  Med_CI_Lower = rep(NA_real_, n),
  Med_CI_Upper = rep(NA_real_, n),
  Inv_Med_CI_Lower = rep(NA_real_, n),
  Inv_Med_CI_Upper = rep(NA_real_, n),
  
  stringsAsFactors = FALSE
)

mediation_models <- vector("list", n)

for (i in seq_len(n)) {
  
  idx <- (i - 1) * n_fields + 1
  
  result_data$Type[i] <- trimws(
    as.character(results[[idx]][1, 1])
  )
  
  result_data$Taxaind[i] <- results[[idx + 1]][1, 1]
  
  result_data$Cogind[i] <- results[[idx + 2]][1, 1]
  
  result_data$Regionind[i] <- results[[idx + 3]][1, 1]
  
  result_data$MatFileName[i] <- trimws(
    as.character(
      results[[idx + n_fields - 1]][1, 1]
    )
  )
}


set.seed(42)

for (i in seq_len(n)) {
  
  idx <- (i - 1) * n_fields + 1
  
  X <- as.numeric(results[[idx + 8]][, 1])
  Y <- as.numeric(results[[idx + 9]][, 1])
  M <- as.numeric(results[[idx + 10]][, 1])
  Age <- as.numeric(results[[idx + 11]][, 1])
  Sex <- as.numeric(results[[idx + 12]][, 1])
  

  stopifnot(
    length(X) == length(Y),
    length(X) == length(M),
    length(X) == length(Age),
    length(X) == length(Sex)
  )
  
  data <- data.frame(
    X = X,
    Y = Y,
    M = M,
    Sex = Sex,
    Age = Age
  )
  
  
  stopifnot(all(is.finite(as.matrix(data))))
  
  cat("\nProcessing record:", i, "/", n, "\n")
  
  # ----------------------------------------------------------
  # X -> M -> Y
  # ----------------------------------------------------------
  
  model.m <- lm(
    M ~ X + Sex + Age,
    data = data
  )
  
  model.y <- lm(
    Y ~ X + M + Sex + Age,
    data = data
  )
  
  med_forward <- mediate(
    model.m,
    model.y,
    treat = "X",
    mediator = "M",
    boot = TRUE,
    sims = 10000,
    conf.level = 0.95
  )
  
  mediation_summary <- summary(med_forward)
  
  result_data$Pval_mediate[i] <- mediation_summary$d.avg.p
  result_data$Pval_direct[i] <- mediation_summary$z.avg.p
  
  result_data$Med[i] <- mediation_summary$d.avg
  
  result_data$Med_CI_Lower[i] <- mediation_summary$d.avg.ci[1]
  result_data$Med_CI_Upper[i] <- mediation_summary$d.avg.ci[2]
  
  # ----------------------------------------------------------
  # M -> X -> Y
  # ----------------------------------------------------------
  
  model.m <- lm(
    X ~ M + Sex + Age,
    data = data
  )
  
  model.y <- lm(
    Y ~ M + X + Sex + Age,
    data = data
  )
  
  med_inverse <- mediate(
    model.m,
    model.y,
    treat = "M",
    mediator = "X",
    boot = TRUE,
    sims = 10000,
    conf.level = 0.95
  )
  
  mediation_summary <- summary(med_inverse)
  
  result_data$Pval_mediate_inverse[i] <- mediation_summary$d.avg.p
  result_data$Pval_direct_inverse[i] <- mediation_summary$z.avg.p
  
  result_data$Inv_Med[i] <- mediation_summary$d.avg
  
  result_data$Inv_Med_CI_Lower[i] <- mediation_summary$d.avg.ci[1]
  result_data$Inv_Med_CI_Upper[i] <- mediation_summary$d.avg.ci[2]
  
  mediation_models[[i]] <- list(
    Record = i,
    Metadata = result_data[i, 1:5],
    Data = data,
    Forward = med_forward,
    Inverse = med_inverse
  )
  
  cat("Record", i, "completed.\n")
}

# ============================================================
# FDR
# ============================================================

unique_com <- unique(
  result_data[, c(
    "Type",
    "Taxaind",
    "Cogind",
    "MatFileName"
  )]
)

for (i in seq_len(nrow(unique_com))) {
  
  comb <- unique_com[i, ]
  
  idx <- which(
    result_data$Type == comb$Type &
      result_data$Taxaind == comb$Taxaind &
      result_data$Cogind == comb$Cogind &
      result_data$MatFileName == comb$MatFileName
  )
  
  result_data$Qval_mediate[idx] <- p.adjust(
    result_data$Pval_mediate[idx],
    method = "BH"
  )
  
  result_data$Qval_mediate_inverse[idx] <- p.adjust(
    result_data$Pval_mediate_inverse[idx],
    method = "BH"
  )
}


final_result <- result_data[
  which(
    result_data$Qval_mediate < 0.05 |
      result_data$Qval_mediate_inverse < 0.05
  ),
]

print(result_data)
print(final_result)

cat("\nTotal records:", n, "\n")

cat(
  "Significant forward mediation:",
  sum(result_data$Qval_mediate < 0.05, na.rm = TRUE),
  "\n"
)

cat(
  "Significant inverse mediation:",
  sum(result_data$Qval_mediate_inverse < 0.05, na.rm = TRUE),
  "\n"
)

cat(
  "Total significant records:",
  nrow(final_result),
  "\n"
)

output_prefix <- tools::file_path_sans_ext(input_file)

write.table(
  result_data,
  file = paste0(output_prefix, "_CI_All.txt"),
  quote = FALSE,
  sep = "\t",
  row.names = FALSE
)


write.table(
  final_result,
  file = paste0(output_prefix, "_CI_Significant.txt"),
  quote = FALSE,
  sep = "\t",
  row.names = FALSE
)

save(
  result_data,
  final_result,
  mediation_models,
  results,
  n_fields,
  n,
  input_file,
  file = paste0(output_prefix, "_Mediation_Complete.RData")
)

writeLines(
  capture.output(sessionInfo()),
  con = paste0(output_prefix, "_SessionInfo.txt")
)

cat("\nAnalysis completed.\n")
