# 使用 trailingOnly = TRUE 只获取用户输入的参数
args <- commandArgs(trailingOnly = TRUE)

# 检查是否提供了必要的参数
if (length(args) < 2) {
  stop("错误：请通过命令行参数指定输入目录和注释文件，例如：Rscript your_script.R /path/to/input_dir annotation.gff3 [gene_id_column]")
}

input_dir <- args[1] # 输入目录
zhushi <- args[2]   # 注释文件路径

# 设置可选的基因ID列参数（第三个参数，默认为"auto"）
gene_id_column <- if (length(args) >= 3) args[3] else "auto"

cat("输入目录:", input_dir, "\n")
cat("注释文件:", zhushi, "\n")
cat("基因ID列:", gene_id_column, "\n")

# 设置工作目录
setwd(input_dir)

# 所需包列表
required_packages <- c("rtracklayer", "dplyr", "data.table", "GenomicRanges")

# 安装函数
install_if_missing <- function(package) {
  if (!requireNamespace(package, quietly = TRUE)) {
    cat("安装包:", package, "\n")
    
    if (package == "rtracklayer" || package == "GenomicRanges") {
      if (!requireNamespace("BiocManager", quietly = TRUE)) {
        install.packages("BiocManager", repos = "https://cloud.r-project.org")
      }
      BiocManager::install(package)
    } else {
      install.packages(package, repos = "https://cloud.r-project.org")
    }
  }
}

# 安装所有需要的包
invisible(lapply(required_packages, install_if_missing))

# 加载包
cat("加载R包...\n")
library(rtracklayer)
library(dplyr)
library(data.table)
library(GenomicRanges)

# 1. 读取注释文件（GTF或GFF3）
cat("正在读取注释文件...\n")
tryCatch({
  if (grepl("\\.gtf$", zhushi, ignore.case = TRUE)) {
    annotation <- rtracklayer::import(zhushi)
  } else if (grepl("\\.gff3?$", zhushi, ignore.case = TRUE)) {
    annotation <- rtracklayer::import(zhushi)
  } else if (grepl("\\.gff$", zhushi, ignore.case = TRUE)) {
    annotation <- rtracklayer::import(zhushi)
  } else {
    stop("注释文件格式不支持，请提供GTF或GFF3格式文件")
  }
  cat("成功读取注释文件，共有", length(annotation), "个注释条目\n")
}, error = function(e) {
  stop("读取注释文件时出错: ", e$message)
})

# 提取外显子信息并获取基因名
cat("提取外显子信息...\n")
exons <- annotation[annotation$type == "exon", ]
if (length(exons) == 0) {
  exons <- annotation[grepl("exon", annotation$type, ignore.case = TRUE), ]
}

if (length(exons) == 0) {
  stop("注释文件中未找到外显子信息")
}

# 智能选择基因ID列的函数
select_gene_id_column <- function(exons, user_choice = "auto") {
  # 可能的基因ID列名（按优先级排序）
  possible_columns <- c("gene_id", "GeneID", "gene_name", "ID", "Parent", "Name")
  
  # 获取exons对象中可用的列名
  available_columns <- names(mcols(exons))
  cat("注释文件中可用的列名:", paste(available_columns, collapse = ", "), "\n")
  
  if (user_choice != "auto") {
    # 用户指定了列名
    if (user_choice %in% available_columns) {
      cat("使用用户指定的基因ID列:", user_choice, "\n")
      return(mcols(exons)[[user_choice]])
    } else {
      stop("错误：指定的列 '", user_choice, "' 不存在于注释文件中。可用的列有: ", 
           paste(available_columns, collapse = ", "))
    }
  }
  
  # 自动检测模式
  cat("自动检测基因ID列...\n")
  for (col in possible_columns) {
    if (col %in% available_columns) {
      cat("自动检测到基因ID列:", col, "\n")
      # 检查该列是否有有效数据
      if (sum(!is.na(mcols(exons)[[col]])) > 0) {
        return(mcols(exons)[[col]])
      } else {
        cat("警告：列", col, "存在但所有值都为NA，尝试下一个候选列\n")
      }
    }
  }
  
  # 如果常规列都没有找到，尝试从attributes中提取
  if ("attributes" %in% available_columns) {
    cat("尝试从attributes属性中提取gene_id...\n")
    attrs <- as.character(mcols(exons)$attributes)
    # 尝试多种可能的属性模式
    patterns <- c("gene_id=([^;]+)", "GeneID=([^;]+)", "ID=([^;]+)")
    
    for (pattern in patterns) {
      gene_ids <- gsub(paste0(".*", pattern, ".*"), "\\1", attrs)
      if (!all(gene_ids == attrs)) { # 如果匹配成功
        cat("从attributes中成功提取基因ID，使用模式:", pattern, "\n")
        return(gene_ids)
      }
    }
  }
  
  stop("未找到有效的基因ID列。请手动指定使用 --id_column 参数。可用的列有: ", 
       paste(available_columns, collapse = ", "))
}

# 使用函数选择基因ID列
gene_id_vector <- select_gene_id_column(exons, gene_id_column)

# 创建外显子位置与基因名的映射 - 使用data.table加速
exon_genes <- data.table(
  chr = as.character(seqnames(exons)),
  start = start(exons),
  end = end(exons),
  gene_id = as.character(gene_id_vector)  # 使用选择出的基因ID列
)

# 去除可能的重复和NA值
exon_genes <- exon_genes[!is.na(gene_id) & !is.na(chr) & gene_id != ""]
exon_genes <- unique(exon_genes)

cat("成功提取", nrow(exon_genes), "个外显子-基因对应关系\n")
cat("基因ID示例:", paste(head(unique(exon_genes$gene_id)), collapse = ", "), "\n")

# 创建GenomicRanges对象用于快速区间查询
exon_gr <- GRanges(
  seqnames = exon_genes$chr,
  ranges = IRanges(start = exon_genes$start, end = exon_genes$end),
  gene_id = exon_genes$gene_id
)

# 2. 获取所有以_clean_ASE.csv结尾的文件
file_pattern <- "_clean_ASE\\.csv$"
file_list <- list.files(pattern = file_pattern, full.names = TRUE)

if (length(file_list) == 0) {
  stop("未找到以'_clean_ASE.csv'结尾的文件")
}

cat("找到", length(file_list), "个待处理文件:\n")
cat(paste("-", file_list, collapse = "\n"), "\n")

# 处理每个文件
for (file_path in file_list) {
  cat("\n正在处理文件:", file_path, "\n")
  
  tryCatch({
    # 使用data.table快速读取大文件
    ase_data <- fread(file_path, check.names = FALSE, sep = "\t", header = TRUE)
    cat("原始数据维度:", dim(ase_data), "\n")
    
    # 检查必要的列是否存在
    if (!"CHROM_POS" %in% colnames(ase_data)) {
      # 尝试检查第一列是否是CHROM_POS
      if (grepl("^Chr\\d+_\\d+", colnames(ase_data)[1]) || 
          grepl("^Chr\\d+_\\d+", ase_data[1, 1])) {
        setnames(ase_data, 1, "CHROM_POS")
        cat("检测到第一列为CHROM_POS信息，已重命名列名\n")
      } else {
        stop("文件中缺少CHROM_POS列且第一列不是有效的CHROM_POS格式")
      }
    }
    
    # 分离染色体和位置信息 - 使用data.table优化
    ase_data[, c("CHROM", "POS") := tstrsplit(CHROM_POS, "_", fixed = TRUE)]
    ase_data[, POS := as.numeric(POS)]
    
    cat("成功分离", nrow(ase_data), "个SNP位点的染色体和位置信息\n")
    
    # 3. 使用GenomicRanges进行快速基因注释
    cat("正在使用GenomicRanges快速注释基因信息...\n")
    
    # 创建SNP的GRanges对象
    snp_gr <- GRanges(
      seqnames = ase_data$CHROM,
      ranges = IRanges(start = ase_data$POS, end = ase_data$POS)
    )
    
    # 使用findOverlaps进行快速区间查询
    overlaps <- findOverlaps(snp_gr, exon_gr)
    
    # 创建基因注释列
    ase_data$GENE <- NA_character_
    
    if (length(overlaps) > 0) {
      # 为每个SNP分配对应的基因
      gene_mapping <- data.table(
        snp_index = queryHits(overlaps),
        gene_id = exon_gr$gene_id[subjectHits(overlaps)]
      )
      
      # 对于每个SNP，如果有多个匹配基因，取第一个
      gene_mapping <- gene_mapping[, .(GENE = first(gene_id)), by = snp_index]
      
      # 将基因信息合并回原数据
      ase_data[gene_mapping$snp_index, GENE := gene_mapping$GENE]
    }
    
    # 统计注释结果
    annotated_count <- sum(!is.na(ase_data$GENE))
    cat("成功注释", annotated_count, "/", nrow(ase_data), "个SNP位点 (", 
        round(annotated_count/nrow(ase_data)*100, 1), "%)\n")
    
    # 4. 删除不需要的列
    cols_to_remove <- c("CHROM_POS", "CHROM", "POS")
    ase_data[, (cols_to_remove) := NULL]
    
    # 5. 对数值列取绝对值
    cat("正在对数值取绝对值...\n")
    
    # 识别数值列（排除GENE列）
    numeric_cols <- names(ase_data)[sapply(ase_data, is.numeric)]
    
    if (length(numeric_cols) > 0) {
      # 对数值列取绝对值
      ase_data[, (numeric_cols) := lapply(.SD, function(x) ifelse(is.na(x), NA, abs(x))), 
               .SDcols = numeric_cols]
    }
    
    # 6. 按GENE列分组求平均值 - 使用data.table优化
    cat("正在按基因分组求平均值...\n")
    
    # 移除没有基因注释的行
    ase_data_annotated <- ase_data[!is.na(GENE)]
    
    if (nrow(ase_data_annotated) > 0) {
      # 按基因分组并计算平均值 - 使用data.table的快速聚合
      gene_means <- ase_data_annotated[, 
        lapply(.SD, mean, na.rm = TRUE), 
        by = GENE, 
        .SDcols = numeric_cols
      ]
      
      cat("分组后得到", nrow(gene_means), "个基因的表达数据\n")
      
      # 生成输出文件名
      output_file <- sub("_clean_ASE\\.csv$", "_gene_ASE.csv", file_path)
      
      # 保存结果
      fwrite(gene_means, output_file, row.names = FALSE, sep = "\t")
      cat("结果已保存到:", output_file, "\n")
      
      # 显示数据摘要
      cat("处理后数据维度:", dim(gene_means), "\n")
      if (ncol(gene_means) > 1) {
        numeric_data <- as.matrix(gene_means[, .SD, .SDcols = -"GENE"])
        cat("数值范围:", 
            round(min(numeric_data, na.rm = TRUE), 2), "~", 
            round(max(numeric_data, na.rm = TRUE), 2), "\n")
      }
    } else {
      cat("警告: 没有成功注释基因的SNP位点，跳过此文件\n")
    }
    
  }, error = function(e) {
    cat("处理文件", file_path, "时出错:", e$message, "\n")
  })
}

cat("\n所有文件处理完成！\n")

