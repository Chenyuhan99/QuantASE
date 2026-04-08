# 使用 trailingOnly = TRUE 只获取用户输入的参数
args <- commandArgs(trailingOnly = TRUE)

# 检查是否提供了参数
if (length(args) == 0) {
  stop("错误：请通过命令行参数指定输入目录，例如：Rscript your_script.R /path/to/input_dir")
}

input_dir <- args[1] # 现在 args[1] 是第一个用户参数
setwd(input_dir)

# 获取当前目录下所有以'_clean_ASE.csv'结尾的文件
file_list <- list.files(pattern = "*_clean_ASE\\.csv$")

# 循环处理每个文件对应的数据框
for (file in file_list) {
  # 提取不包含"_clean_ASE.csv"部分的基本文件名作为sample_name
  sample_name <- sub("_clean_ASE\\.csv$", "", file)
  
  # 读取CSV文件（制表符分隔）
  ase_data <- read.csv(file, sep = "\t", row.names = 1)  # 设置第一列为行名
  
  # 打印当前处理的样本信息
  cat("正在处理样本:", sample_name, "\n")
  cat("数据框维度:", dim(ase_data), "\n")
  cat("列名:", colnames(ase_data), "\n\n")
  
  # 从列名中提取时间点信息
  # 假设列名格式为"品种.时期"，如"AA.daf30", "BB.daf45"等
  all_colnames <- colnames(ase_data)
  
  # 使用正则表达式提取时间点部分（点后面的内容）
  time_points <- unique(gsub(".*\\.", "", all_colnames))
  
  # 打印提取到的时间点
  cat("从列名中提取的时间点:", time_points, "\n\n")
  
  ##########################################################
  # 处理每个时间点
  for(time in time_points) {
    # 动态匹配列名（匹配以指定时间点结尾的列）
    target_cols <- grep(paste0("\\.", time, "$"), colnames(ase_data), value = TRUE, ignore.case = TRUE)
    
    if(length(target_cols) == 0) {
      warning(paste("在样本", sample_name, "中未找到时间点", time, "对应的列"))
      next
    }
    
    # 如果有多个匹配，取第一个（或者您可以根据需要调整）
    target_col <- target_cols[1]
    
    # 提取>1的行名（p1）
    p1_rows <- rownames(ase_data[!is.na(ase_data[[target_col]]) & ase_data[[target_col]] > 1, ])
    if(length(p1_rows) > 0) {
      writeLines(p1_rows, paste0(sample_name, "_", time, "_p1.txt"))
    }
    
    # 提取<-1的行名（p0）
    p0_rows <- rownames(ase_data[!is.na(ase_data[[target_col]]) & ase_data[[target_col]] < -1, ])
    if(length(p0_rows) > 0) {
      writeLines(p0_rows, paste0(sample_name, "_", time, "_p0.txt"))
    }
    
    cat(sprintf("样本%s, 时间点%s: 已生成 %s_p1.txt (%d行) 和 %s_p0.txt (%d行)\n",
                sample_name, time, time, length(p1_rows), time, length(p0_rows)))
  }
  
  # 从列名中提取时间点和品种信息
  all_colnames <- colnames(ase_data)
  time_points <- unique(gsub(".*\\.", "", all_colnames))  # 提取时期（点后面的部分）
  breeds <- unique(gsub("\\..*", "", all_colnames))       # 提取品种（点前面的部分）
  
  cat("从列名中提取的时间点:", time_points, "\n")
  cat("从列名中提取的品种:", breeds, "\n\n")
  
  # 创建空矩阵来存储p1和p0计数，行对应时期，列对应品种
  p1_matrix <- matrix(0, nrow = length(time_points), ncol = length(breeds))
  rownames(p1_matrix) <- time_points
  colnames(p1_matrix) <- breeds
  
  p0_matrix <- matrix(0, nrow = length(time_points), ncol = length(breeds))
  rownames(p0_matrix) <- time_points
  colnames(p0_matrix) <- breeds
  
  # 循环每个列名，统计每个品种-时期组合的计数
  for (col_name in all_colnames) {
    # 从列名提取品种和时期
    breed <- gsub("\\..*", "", col_name)  # 提取点前部分作为品种
    time <- gsub(".*\\.", "", col_name)   # 提取点后部分作为时期
    
    # 确保提取的品种和时期有效
    if (time %in% time_points && breed %in% breeds) {
      # 获取该列数据，并忽略NA值
      col_data <- ase_data[[col_name]]
      valid_data <- col_data[!is.na(col_data)]
      
      # 统计p1（>1）和p0（<-1）的位点数量
      p1_count <- sum(valid_data > 1)
      p0_count <- sum(valid_data < -1)
      
      # 将计数填充到矩阵
      p1_matrix[time, breed] <- p1_count
      p0_matrix[time, breed] <- p0_count
    }
  }
  
  # 将矩阵转换为数据框，并添加时期列作为第一列（用于输出）
  p1_df <- as.data.frame(p1_matrix)
  p1_df$时期 <- rownames(p1_df)
  p1_df <- p1_df[, c("时期", breeds)]  # 重排列，时期在第一列
  
  p0_df <- as.data.frame(p0_matrix)
  p0_df$时期 <- rownames(p0_df)
  p0_df <- p0_df[, c("时期", breeds)]
  
  # 输出CSV表格文件[1,2](@ref)
  p1_file <- paste0(sample_name, "_p1_counts.csv")
  p0_file <- paste0(sample_name, "_p0_counts.csv")
  write.csv(p1_df, file = p1_file, row.names = FALSE)
  write.csv(p0_df, file = p0_file, row.names = FALSE)
  
  cat("已生成偏向型位点计数表格:\n")
  cat("  - p1计数（值>1）:", p1_file, "\n")
  cat("  - p0计数（值<-1）:", p0_file, "\n")
  
  # 打印表格内容到控制台以便检查
  cat("\np1计数表格内容:\n")
  print(p1_df)
  cat("\np0计数表格内容:\n")
  print(p0_df)
  cat("\n")
}

cat("所有_clean_ASE样本处理完成！\n")

# 获取所有需要合并的CSV文件列表
file_list <- list.files(pattern = "*_p[01]_counts\\.csv$") # 根据你的文件名调整模式

# 初始化一个空的数据框，用于存放最终合并的结果
combined_data <- data.frame()

# 循环读取并合并每个文件
for (file in file_list) {
  # 读取CSV文件，确保将横坐标列设为行名或保留为普通列
  # 假设横坐标在第一列，且CSV文件没有将这一列自动设为行名
  current_data <- read.csv(file, row.names = 1) # 设置第一列为行名
  # 如果希望横坐标作为普通列（例如列名为"ID"）便于merge操作，可以这样读入：
  # current_data <- read.csv(file)
  
  # 如果是首次循环，直接将当前数据赋值给合并后的数据
  if (nrow(combined_data) == 0) {
    combined_data <- current_data
  } else {
    # 后续循环中，按行名合并（all=TRUE表示全连接，保留所有行）
    combined_data <- merge(combined_data, current_data, by = "row.names", all = TRUE)
    # 将合并后的"Row.names"列重新设为行名，并删除该列
    rownames(combined_data) <- combined_data$Row.names
    combined_data$Row.names <- NULL
  }
}

# 获取当前的列名
current_colnames <- colnames(combined_data)

# 使用gsub进行替换：将.x替换为.0，将.y替换为.1
new_colnames <- gsub("\\.x$", ".0", current_colnames)  # 替换末尾的.x为.0
new_colnames <- gsub("\\.y$", ".1", new_colnames)     # 替换末尾的.y为.1

# 将新的列名赋值给数据框
colnames(combined_data) <- new_colnames

# 使用 t() 函数对 combined_data 进行转置
transposed_data <- t(combined_data)

# 将转置后的结果（矩阵）转换回数据框，因为 t() 函数返回的是矩阵
transposed_data <- as.data.frame(transposed_data)

# 将合并后的数据写入新的汇总CSV文件
# 如果需要将行名保存为CSV中的第一列，使用row.names=TRUE
write.csv(transposed_data, "all_combined.csv", row.names = TRUE)

cat("已生成合并的clean_ASE计数表格: all_combined.csv\n")

##########################################################
# 以下为新增部分：处理以_gene_ASE.csv结尾的文件[3,9](@ref)
##########################################################

cat("\n开始处理_gene_ASE文件...\n")

# 获取当前目录下所有以'_gene_ASE.csv'结尾的文件
gene_file_list <- list.files(pattern = "*_gene_ASE\\.csv$")

# 初始化一个列表来存储每个样本的p计数表格，用于后续合并
gene_p_counts_list <- list()

for (file in gene_file_list) {
  # 提取样本名
  sample_name <- sub("_gene_ASE\\.csv$", "", file)
  
  # 读取CSV文件（制表符分隔）[1,2](@ref)
  gene_data <- read.csv(file, sep = "\t", row.names = 1)
  
  # 打印信息
  cat("正在处理基因ASE样本:", sample_name, "\n")
  cat("数据框维度:", dim(gene_data), "\n")
  cat("列名:", colnames(gene_data), "\n\n")
  
  # 提取时间点和品种
  all_colnames <- colnames(gene_data)
  time_points <- unique(gsub(".*\\.", "", all_colnames))
  breeds <- unique(gsub("\\..*", "", all_colnames))
  
  cat("从列名中提取的时间点:", time_points, "\n")
  cat("从列名中提取的品种:", breeds, "\n\n")
  
  # 创建空矩阵存储p计数（只p1，因为无负数）[6,8](@ref)
  p_matrix <- matrix(0, nrow = length(time_points), ncol = length(breeds))
  rownames(p_matrix) <- time_points
  colnames(p_matrix) <- breeds
  
  # 循环每个列名，统计每个品种-时期组合的p计数（值>1）
  for (col_name in all_colnames) {
    breed <- gsub("\\..*", "", col_name)
    time <- gsub(".*\\.", "", col_name)
    if (time %in% time_points && breed %in% breeds) {
      col_data <- gene_data[[col_name]]
      valid_data <- col_data[!is.na(col_data)]
      p_count <- sum(valid_data > 1)  # 只统计>1
      p_matrix[time, breed] <- p_count
    }
  }
  
  # 转换为数据框，并添加时期列
  p_df <- as.data.frame(p_matrix)
  p_df$时期 <- rownames(p_df)
  p_df <- p_df[, c("时期", breeds)]
  
  # 输出p计数表格[1,2](@ref)
  p_file <- paste0(sample_name, "_p_counts.csv")
  write.csv(p_df, file = p_file, row.names = FALSE)
  cat("已生成p计数表格:", p_file, "\n")
  
  # 保存到列表，用于后续合并
  gene_p_counts_list[[sample_name]] <- p_df
  
  # 另外，对于每个时期，生成p位点列表文件（.txt）[3](@ref)
  for(time in time_points) {
    target_cols <- grep(paste0("\\.", time, "$"), colnames(gene_data), value = TRUE, ignore.case = TRUE)
    if(length(target_cols) == 0) {
      warning(paste("在基因样本", sample_name, "中未找到时间点", time, "对应的列"))
      next
    }
    
    # 取第一个匹配列（与原脚本逻辑一致）
    target_col <- target_cols[1]
    
    # 提取>1的行名（p）[6,8](@ref)
    p_rows <- rownames(gene_data[!is.na(gene_data[[target_col]]) & gene_data[[target_col]] > 1, ])
    if(length(p_rows) > 0) {
      # 输出位点列表文件，命名为"sample_time_p.txt"
      p_txt_file <- paste0(sample_name, "_", time, "_p.txt")
      writeLines(p_rows, p_txt_file)
      cat(sprintf("样本%s, 时间点%s: 已生成 %s_p.txt (%d行)\n", sample_name, time, time, length(p_rows)))
    } else {
      cat(sprintf("样本%s, 时间点%s: 无p位点\n", sample_name, time))
    }
  }
}

# 合并所有样本的p计数表格为all_combined_gene.csv[9,10](@ref)
if(length(gene_p_counts_list) > 0) {
  # 获取所有_gene样本的p计数CSV文件
  gene_p_files <- list.files(pattern = "*_p_counts\\.csv$")
  
  # 初始化合并数据框
  combined_gene_data <- data.frame()
  
  for (file in gene_p_files) {
    # 读取CSV文件
    current_data <- read.csv(file)
    # 设时期为行名
    rownames(current_data) <- current_data$时期
    current_data$时期 <- NULL  # 移除时期列
    # 现在current_data的行是时期，列是品种
    # 提取样本名从文件名
    sample_name <- sub("_p_counts\\.csv$", "", file)
    # 为列名添加样本前缀
    colnames(current_data) <- paste(sample_name, colnames(current_data), sep = "_")
    
    if (nrow(combined_gene_data) == 0) {
      combined_gene_data <- current_data
    } else {
      # 按行名合并（时期）
      combined_gene_data <- merge(combined_gene_data, current_data, by = "row.names", all = TRUE)
      rownames(combined_gene_data) <- combined_gene_data$Row.names
      combined_gene_data$Row.names <- NULL
    }
  }
  
  # 转置[2](@ref)
  transposed_gene_data <- as.data.frame(t(combined_gene_data))
  # 输出合并后的CSV
  write.csv(transposed_gene_data, "all_combined_gene.csv", row.names = TRUE)
  cat("已生成合并的基因ASE计数表格: all_combined_gene.csv\n")
} else {
  cat("没有找到基因ASE文件可处理。\n")
}

cat("所有文件处理完成！\n")

# 获取所有以 '_counts.csv' 结尾的文件列表
files_to_delete <- list.files(pattern = "*_counts\\.csv$")

# 检查是否找到了文件
if (length(files_to_delete) > 0) {
  # 删除文件
  delete_result <- file.remove(files_to_delete)
}