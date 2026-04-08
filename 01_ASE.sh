#!/bin/bash

# 默认值设置
dna_vcf=""
period_order_file=""

# 修正的 getopts 处理
while getopts ":p:d:" opt; do
  case $opt in
    p)
      period_order_file="$OPTARG"
      echo "指定了时期排序文件: $period_order_file"
      ;;
    d)
      dna_vcf="$OPTARG"
      echo "指定了DNA VCF文件: $dna_vcf"
      ;;
    :)
      echo "错误: 选项 -$OPTARG 需要一个参数。" >&2
      exit 1
      ;;
    \?)
      echo "错误: 不认识的选项 -$OPTARG" >&2
      exit 1
      ;;
  esac
done

# 移除已处理的选项
shift $((OPTIND-1))

# 检查必需的位置参数
if [ $# -lt 2 ]; then
  echo "用法: $0 [OPTIONS] input_dir rna_vcf" >&2
  echo "选项:" >&2
  echo "  -p FILE  指定时期排序文件" >&2
  echo "  -d FILE  指定DNA VCF文件" >&2
  echo "示例:" >&2
  echo "  $0 -d dna.vcf -p order.txt /path/to/output rna.vcf" >&2
  exit 1
fi

# 分配位置参数
input_dir=$1
rna_vcf=$2

# 进入工作目录并检查RNA文件
cd "$input_dir" || { echo "无法进入目录: $input_dir"; exit 1; }
if [[ ! -f "$rna_vcf" ]]; then
    echo "错误: RNA VCF文件不存在: $rna_vcf"
    exit 1
fi

# 检查DNA文件是否存在（如果提供了参数）
if [[ -n "$dna_vcf" ]]; then
    if [[ ! -f "$dna_vcf" ]]; then
        echo "错误: DNA VCF文件不存在: $dna_vcf"
        exit 1
    fi
    echo "检测到DNA VCF文件，将执行完整的DNA-RNA ASE校正流程"
else
    echo "未提供DNA VCF文件，将跳过DNA处理"
fi

# 检查时期排序文件是否存在（如果提供了参数）
if [[ -n "$period_order_file" ]]; then
    if [[ ! -f "$period_order_file" ]]; then
        echo "错误: 时期排序文件不存在: $period_order_file"
        exit 1
    fi
    echo "检测到时期排序文件，将按照指定顺序排列结果列"
else
    echo "未提供时期排序文件，将使用默认智能排序"
fi



################################## RNA整理（只保留要计算内容）
awk -v OFS="\t" '
  /^#CHROM/ {
    printf "%s", $1;  # 保留 CHROM
    for (i=10; i<=NF; i++) printf "%s%s", OFS, $i;  # 从第10列开始输出
    print "";  # 换行
    next
  }
  !/^#/ {
    printf "%s_%s", $1, $2;  # 合并 CHROM 和 POS
    for (i=10; i<=NF; i++) {
      # 提取第一个 : 和第二个 : 之间的内容
      split($i, parts, ":");  # 用 : 分割字段
      if (length(parts) >= 2) {  # 确保至少有两个部分
        printf "%s%s", OFS, parts[2];  # 输出第二个字段（第一个 : 和第二个 : 之间的内容）
      } else {
        printf "%s", OFS;  # 如果没有足够的分隔符，输出空值
      }
    }
    print "";  # 换行
  }
' $rna_vcf > my_rna_need.vcf

############ 根据是否有DNA文件采取不同的处理策略
if [[ -n "$dna_vcf" ]]; then
    ################################# 提取DNA数据中的0/1基因型位点（仅在提供DNA文件时执行）
    awk -v OFS="\t" '
      /^#CHROM/ {
        printf "%s", $1;  # 保留 CHROM
        for (i=10; i<=NF; i++) printf "%s%s", OFS, $i;  # 从第10列开始输出
        print "";  # 换行
        next
      }
      !/^#/ {
        printf "%s_%s", $1, $2;  # 合并 CHROM 和 POS
        for (i=10; i<=NF; i++) printf "%s%s", OFS, substr($i, 1, 3);  # 截取样本列前3字符
        print ""
      }
    ' $dna_vcf > my_dna_need.vcf

    # 按照品种分表提取0/1基因型的位点
    awk -v OFS="\t" '
      NR == 1 {  # 处理表头（列名）
        for (i=2; i<=NF; i++) {
          colnames[i] = $i;  # 存储列名
          printf "" > ($i ".tmp");  # 创建临时文件（避免空文件）
        }
        next;
      }
      {
        for (i=2; i<=NF; i++) {
          if ($i == "0/1") {
            print $1 >> (colnames[i] ".tmp");  # 输出 CHROM_POS 到对应文件
          }
        }
      }
      END {
        # 检查临时文件是否有内容，有则重命名为正式文件
        for (i=2; i<=NF; i++) {
          cmd = "test -s " colnames[i] ".tmp && mv " colnames[i] ".tmp " colnames[i] ".txt || rm " colnames[i] ".tmp";
          system(cmd);
        }
      }
    ' my_dna_need.vcf
else
    ################################# 没有DNA文件时的处理：创建包含所有RNA位点的通用列表
    echo "创建通用RNA位点列表用于分析..."
    awk -F'\t' '!/^#/ {print $1 "_" $2}' "$rna_vcf" > universal_sites.txt
    
    # 为每个RNA样本创建对应的位点文件
    awk -F'\t' '
      /^#CHROM/ {
        for(i=10; i<=NF; i++) {
          sample_file = $i ".txt"
          print "Creating universal site list for sample: " $i
          system("cp universal_sites.txt " sample_file)
        }
        next
      }
    ' "$rna_vcf"
fi

############ rna_vcf分样品根据txt文件提取对应内容生成为csv文件
# 步骤1：预处理VCF文件
awk 'BEGIN {FS=OFS="\t"} 
  NR==1 {
    # 存储表头列名
    for(i=2;i<=NF;i++) cols[i]=$i; 
    next
  } 
  {
    # 存储完整行数据
    rows[$1]=$0
  } 
  END {
    print "Total rows stored:", length(rows)
  }' "my_rna_need.vcf" > vcf_data.tmp

# 步骤2：处理每个样品文件
for txt_file in *.txt; do
  sample_name=$(basename "$txt_file" .txt)
  echo "Processing sample: $sample_name"

  # 获取匹配的列号和完整列名
  matched_cols=$(awk -v sample="$sample_name" -F'\t' '
    NR==1 {
      for(i=2;i<=NF;i++) {
        if($i ~ "^"sample) {
          printf "%d:%s ",i,$i
        }
      }
    }
  ' "my_rna_need.vcf")

  if [ -z "$matched_cols" ]; then
    echo "警告：未找到样品 '$sample_name' 的匹配列"
    continue
  fi

  # 生成TSV文件
  awk -F'\t' -v OFS='\t' -v sample="$sample_name" -v cols="$matched_cols" '
    BEGIN {
      # 解析列信息
      split(cols, pairs, " ")
      header = "CHROM_POS"
      delete col_nums
      for(i in pairs) {
        split(pairs[i], arr, ":")
        col_nums[i] = arr[1]
        col_names[i] = arr[2]
        header = header OFS col_names[i]
      }
      print header
    }
    # 加载TXT文件中的CHROM_POS
    ARGIND==1 {
      targets[$1]=1
      next
    }
    # 处理VCF数据
    ARGIND==2 {
      if($1 in targets) {
        line = $1
        for(i in col_nums) {
          split($0, fields, "\t")
          val = fields[col_nums[i]]
          line = line OFS (val==""?"NA":val)
        }
        print line
      }
    }
  ' "$txt_file" "my_rna_need.vcf" > "${sample_name}.csv"

  echo "生成 ${sample_name}.csv，包含 $(awk -F'\t' 'NR==1{print NF-1}' "${sample_name}.csv") 列数据"
done

# 清理临时文件
rm -f vcf_data.tmp

######## 删除多倍体行
for csv_file in *.csv; do
  echo "正在处理文件: $csv_file"
  
  # 使用临时文件处理
  tmp_file="${csv_file}.tmp"
  
  # 过滤逻辑：检查每列是否都只包含一个逗号
  awk -F'\t' '
    NR==1 {print; next}  # 保留标题行
    {
      valid = 1  # 标记行是否有效
      # 检查第2列到最后一列
      for(i=2; i<=NF; i++) {
        # 统计字段中的逗号数量
        comma_count = gsub(/,/, "&", $i)
        if (comma_count != 1) {  # 如果不等于1个逗号
          valid = 0
          break
        }
      }
      if (valid) print  # 输出符合条件的行
    }
  ' "$csv_file" > "$tmp_file"
  
  # 替换原文件
  mv "$tmp_file" "$csv_file"
  
  echo "处理完成，保留行数: $(wc -l < "$csv_file")"
done

###################################### 基于公式对counts数进行计算确定偏向性矩阵
# 处理函数
process_file() {
    local input_file="$1"
    local output_file="${input_file%.*}_ASE.csv"
    
    awk -v OFS="\t" '
    BEGIN {
        split("", cache)
    }
    function log2(x) {
        if (x <= 0) return 0  # 安全处理
        return log(x)/0.6931471805599453  # ln(x)/ln(2)
    }
    NR == 1 { print; next }  # 保留标题行
    {
        printf "%s", $1  # 打印第一列
        for (i=2; i<=NF; i++) {
            split($i, a, /[,，]/)  # 支持中文/英文逗号
            x = a[1] + 0.0001
            y = a[2] + 0.0001
            ratio = y/x
            # 计算log2并保留4位小数
            res = log2(ratio)
            printf "%s%.4f", OFS, res
        }
        print ""  # 换行
    }
    ' "$input_file" > "$output_file"
    
    echo "已生成: $output_file"
}

# 批量处理当前目录所有CSV
for csv_file in *.csv; do
    if [[ "$csv_file" != *_ASE.csv ]]; then  # 跳过已处理的文件
        echo "正在处理: $csv_file"
        process_file "$csv_file"
    fi
done

echo "RNA ASE计算完成！"

# 如果有DNA VCF文件，对DNA文件进行相同计算操作
if [[ -n "$dna_vcf" ]]; then
    ################################## DNA整理（只保留要计算内容）
    awk -v OFS="\t" '
      /^#CHROM/ {
        printf "%s", $1;  # 保留 CHROM
        for (i=10; i<=NF; i++) printf "%s%s", OFS, $i;  # 从第10列开始输出
        print "";  # 换行
        next
      }
      !/^#/ {
        printf "%s_%s", $1, $2;  # 合并 CHROM 和 POS
        for (i=10; i<=NF; i++) {
          # 提取第一个 : 和第二个 : 之间的内容
          split($i, parts, ":");  # 用 : 分割字段
          if (length(parts) >= 2) {  # 确保至少有两个部分
            printf "%s%s", OFS, parts[2];  # 输出第二个字段（第一个 : 和第二个 : 之间的内容）
          } else {
            printf "%s", OFS;  # 如果没有足够的分隔符，输出空值
          }
        }
        print "";  # 换行
      }
    ' $dna_vcf > my_dna_need_count.vcf

    ############ dna_vcf分样品根据txt文件提取对应内容生成为csv文件
    # 步骤1：预处理VCF文件
    awk 'BEGIN {FS=OFS="\t"} 
      NR==1 {
        # 存储表头列名
        for(i=2;i<=NF;i++) cols[i]=$i; 
        next
      } 
      {
        # 存储完整行数据
        rows[$1]=$0
      } 
      END {
        print "Total rows stored:", length(rows)
      }' "my_dna_need_count.vcf" > vcf_data_dna.tmp

    # 步骤2：处理每个样品文件
    for txt_file in *.txt; do
      sample_name=$(basename "$txt_file" .txt)
      echo "Processing DNA sample: $sample_name"

      # 获取匹配的列号和完整列名
      matched_cols=$(awk -v sample="$sample_name" -F'\t' '
        NR==1 {
          for(i=2;i<=NF;i++) {
            if($i ~ "^"sample) {
              printf "%d:%s ",i,$i
            }
          }
        }
      ' "my_dna_need_count.vcf")

      if [ -z "$matched_cols" ]; then
        echo "警告：未找到DNA样品 '$sample_name' 的匹配列"
        continue
      fi

      # 生成TSV文件
      awk -F'\t' -v OFS='\t' -v sample="$sample_name" -v cols="$matched_cols" '
        BEGIN {
          # 解析列信息
          split(cols, pairs, " ")
          header = "CHROM_POS"
          delete col_nums
          for(i in pairs) {
            split(pairs[i], arr, ":")
            col_nums[i] = arr[1]
            col_names[i] = arr[2]
            header = header OFS col_names[i]
          }
          print header
        }
        # 加载TXT文件中的CHROM_POS
        ARGIND==1 {
          targets[$1]=1
          next
        }
        # 处理VCF数据
        ARGIND==2 {
          if($1 in targets) {
            line = $1
            for(i in col_nums) {
              split($0, fields, "\t")
              val = fields[col_nums[i]]
              line = line OFS (val==""?"NA":val)
            }
            print line
          }
        }
      ' "$txt_file" "my_dna_need_count.vcf" > "${sample_name}.dna.csv"

      echo "生成 ${sample_name}.dna.csv，包含 $(awk -F'\t' 'NR==1{print NF-1}' "${sample_name}.dna.csv") 列数据"
    done

    # 清理临时文件
    rm -f vcf_data_dna.tmp

    ######## 删除DNA多倍体行
    for dna_csv_file in *.dna.csv; do
      echo "正在处理DNA文件: $dna_csv_file"
      
      # 使用临时文件处理
      tmp_file="${dna_csv_file}.tmp"
      
      # 过滤逻辑：检查每列是否都只包含一个逗号
      awk -F'\t' '
        NR==1 {print; next}  # 保留标题行
        {
          valid = 1  # 标记行是否有效
          # 检查第2列到最后一列
          for(i=2; i<=NF; i++) {
            # 统计字段中的逗号数量
            comma_count = gsub(/,/, "&", $i)
            if (comma_count != 1) {  # 如果不等于1个逗号
              valid = 0
              break
            }
          }
          if (valid) print  # 输出符合条件的行
        }
      ' "$dna_csv_file" > "$tmp_file"
      
      # 替换原文件
      mv "$tmp_file" "$dna_csv_file"
      
      echo "处理完成，保留行数: $(wc -l < "$dna_csv_file")"
    done

    ###################################### 基于公式对DNA counts数进行计算
    # 处理函数
    process_dna_file() {
        local input_file="$1"
        local output_file="${input_file%.*}_dna_ASE.csv"
        
        awk -v OFS="\t" '
        BEGIN {
            split("", cache)
        }
        function log2(x) {
            if (x <= 0) return 0  # 安全处理
            return log(x)/0.6931471805599453  # ln(x)/ln(2)
        }
        NR == 1 { print; next }  # 保留标题行
        {
            printf "%s", $1  # 打印第一列
            for (i=2; i<=NF; i++) {
                split($i, a, /[,，]/)  # 支持中文/英文逗号
                x = a[1] + 0.0001
                y = a[2] + 0.0001
                ratio = y/x
                # 计算log2并保留4位小数
                res = log2(ratio)
                printf "%s%.4f", OFS, res
            }
            print ""  # 换行
        }
        ' "$input_file" > "$output_file"
        
        echo "已生成: $output_file"
    }

    # 批量处理当前目录所有DNA CSV文件
    for dna_csv_file in *.dna.csv; do
        if [[ "$dna_csv_file" != *_dna_ASE.csv ]]; then  # 跳过已处理的文件
            echo "正在处理: $dna_csv_file"
            process_dna_file "$dna_csv_file"
        fi
    done

    echo "DNA ASE计算完成！"

    ###################################### ASE值校正（RNA ASE - DNA ASE）
    echo "开始执行ASE值校正（RNA ASE - DNA ASE）..."

    for rna_ase_file in *_ASE.csv; do
        # 跳过已生成的clean文件和dna文件
        if [[ "$rna_ase_file" == *_clean_ASE.csv || "$rna_ase_file" == *_dna_ASE.csv ]]; then
            continue
        fi
        
        # 获取文件前缀
        prefix="${rna_ase_file%_ASE.csv}"
        
        # 构建对应的DNA ASE文件名
        dna_ase_file="${prefix}.dna_dna_ASE.csv"
        output_file="${prefix}_clean_ASE.csv"
        
        # 检查对应的DNA ASE文件是否存在
        if [[ ! -f "$dna_ase_file" ]]; then
            echo "警告: 未找到与 $rna_ase_file 对应的DNA ASE文件 $dna_ase_file，跳过处理。"
            continue
        fi
        
        echo "正在处理: $rna_ase_file 减去 $dna_ase_file ..."
        
        # 使用awk进行减法计算
        awk -F'\t' -v OFS='\t' '
            # 读取DNA文件（第一个文件）
            NR == FNR {
                if (FNR == 1) next  # 跳过DNA标题行
                dna_values[$1] = $2  # 存储CHROM_POS对应的DNA值
                next
            }
            
            # 读取RNA文件（第二个文件）
            {
                current_key = $1  # 当前行的CHROM_POS
                
                # 处理标题行：直接输出RNA的完整标题
                if (FNR == 1) {
                    print $0
                    next
                }
                
                # 如果有对应的DNA值
                if (current_key in dna_values) {
                    printf "%s", $1  # 输出CHROM_POS
                    dna_val = dna_values[current_key]
                    
                    # 对RNA的每一列减去DNA值
                    for (j=2; j<=NF; j++) {
                        rna_val = $j
                        # 安全计算：检查是否为有效数值
                        if (rna_val != "" && rna_val != "NA" && dna_val != "" && dna_val != "NA") {
                            diff = sprintf("%.4f", rna_val - dna_val)  # 保留4位小数
                            printf "%s%s", OFS, diff
                        } else {
                            printf "%sNA", OFS
                        }
                    }
                    print ""  # 换行
                } else {
                    # 处理没有匹配DNA值的行：输出NA
                    printf "%s", $1
                    for (j=2; j<=NF; j++) {
                        printf "%sNA", OFS
                    }
                    print ""
                }
            }
        ' "$dna_ase_file" "$rna_ase_file" > "$output_file"
        
        # 检查输出结果
        if [[ -s "$output_file" ]]; then
            line_count=$(wc -l < "$output_file")
            echo "已生成校正文件: $output_file, 包含 $line_count 行数据"
        else
            rm -f "$output_file"
        fi
    done

    echo "ASE值校正处理完成！"
else
    ###################################### 没有DNA文件时，直接将RNA ASE作为最终结果
    echo "没有DNA文件，直接将RNA ASE结果作为最终结果..."
    
    for rna_ase_file in *_ASE.csv; do
        if [[ "$rna_ase_file" == *_dna_ASE.csv ]]; then
            continue
        fi
        
        prefix="${rna_ase_file%_ASE.csv}"
        output_file="${prefix}_clean_ASE.csv"
        
        # 复制RNA ASE文件为最终结果
        cp "$rna_ase_file" "$output_file"
        echo "已复制 $rna_ase_file 为最终结果 $output_file"
    done
fi

###################################### 清理中间文件
echo "开始清理中间文件..."

# 删除主要的中间VCF文件
rm -f my_rna_need.vcf

# 根据是否有DNA文件决定删除哪些DNA相关文件
if [[ -n "$dna_vcf" ]]; then
    rm -f my_dna_need.vcf my_dna_need_count.vcf
else
    rm -f universal_sites.txt
fi

# 删除所有样本特定的中间文件，但保留最终结果
for file in *; do
    if [[ -f "$file" ]]; then
        # 保留最终结果文件
        if [[ "$file" == *_clean_ASE.csv ]]; then
            continue
        fi
        # 删除中间文件
        if [[ "$file" == *.tmp ]] || 
           [[ "$file" == *.txt ]] || 
           [[ "$file" == *.csv && "$file" != *_clean_ASE.csv ]] || 
           [[ "$file" == *_.csv ]]; then
            rm -f "$file"
        fi
    fi
done

echo "中间文件清理完成！"

if [[ -n "$dna_vcf" ]]; then
    echo "所有处理完成！最终校正结果保存在 *_clean_ASE.csv 文件中。"
else
    echo "所有处理完成！直接使用RNA ASE结果，保存在 *_clean_ASE.csv 文件中。"
    
    ###################################### 无DNA时：合并相同前缀（第一个-前）的_clean_ASE.csv文件
    echo -e "\n开始执行无DNA模式的结果合并：按第一个'-'前的前缀分组..."
    
    # 步骤1：创建文件分组（key=第一个'-'前的前缀，value=文件列表）
    declare -A file_groups
    for clean_file in *_clean_ASE.csv; do
        # 提取第一个'-'前的前缀（如 "sampleA-rep1_clean_ASE.csv" → "sampleA"）
        prefix=$(echo "$clean_file" | cut -d'-' -f1)
        file_groups["$prefix"]+="$clean_file "
    done
    
    # 步骤2：合并每个分组的文件
    for group_prefix in "${!file_groups[@]}"; do
        file_list=${file_groups["$group_prefix"]}
        file_count=$(echo "$file_list" | wc -w)
        
        echo -e "\n=== 处理分组: $group_prefix（包含 $file_count 个文件）==="
        echo "文件列表: $file_list"
        
        # 输出合并后的文件名
        merged_file="${group_prefix}_clean_ASE.csv"
        
        # 步骤2.1：用awk合并文件（按CHROM_POS对齐，列名=第一个'_'前的内容）
        awk -F'\t' -v OFS='\t' '
            BEGIN {
                # 初始化变量：存储所有文件的列名和数据
                file_idx = 0
                split("", chrom_data)  # chrom_data[CHROM_POS][列索引] = 值
                split("", col_names)   # 列名数组（索引从1开始，0=CHROM_POS）
                col_names[0] = "CHROM_POS"
            }
            
            # 处理每个输入文件
            FILENAME != prev_file {
                file_idx++
                prev_file = FILENAME
                
                # 提取当前文件的列名（第一个'_'前的内容，如 "sampleA-rep1_clean_ASE.csv" → "sampleA-rep1"）
                split(FILENAME, parts, "_")
                current_col_name = parts[1]
                col_names[file_idx] = current_col_name
                next
            }
            
            # 处理文件内容
            {
                chrom_pos = $1
                if (NR == 1) next  # 跳过每个文件的标题行
                
                # 存储当前文件的ASE值（所有文件的第二列都是ASE值，因原文件是单样本）
                chrom_data[chrom_pos][file_idx] = $2
            }
            
            # 最终输出合并结果
            END {
                # 输出表头
                for (i=0; i<=file_idx; i++) {
                    printf "%s%s", col_names[i], (i == file_idx ? "\n" : OFS)
                }
                
                # 输出所有CHROM_POS的合并数据
                for (chrom_pos in chrom_data) {
                    printf "%s", chrom_pos
                    for (i=1; i<=file_idx; i++) {
                        # 缺失值填充NA
                        val = (chrom_data[chrom_pos][i] != "" ? chrom_data[chrom_pos][i] : "NA")
                        printf "%s%s", OFS, val
                    }
                    print ""
                }
            }
        ' $file_list > "$merged_file"
        
        # 步骤2.2：验证合并结果
        if [[ -s "$merged_file" ]]; then
            row_count=$(wc -l < "$merged_file")
            col_count=$(awk -F'\t' 'NR==1{print NF}' "$merged_file")
            echo "✅ 合并成功！生成文件: $merged_file"
            echo "   数据维度: $((row_count-1)) 行位点 × $((col_count-1)) 列样本"
        else
            echo "❌ 合并失败！$merged_file 为空文件，已删除"
            rm -f "$merged_file"
            continue
        fi
        
        # 步骤2.3：删除原单个文件（保留合并后的文件）
        echo "清理原单个文件..."
        for file in $file_list; do
            rm -f "$file"
            echo "   - 删除: $file"
        done
    done
    
    echo -e "\n📊 合并完成！最终结果文件："
    ls -1 *_merged_clean_ASE.csv
    echo -e "\n所有处理结束！"
fi

####################################### 智能排序最终结果文件
echo "开始对最终结果文件进行智能排序..."

# 基于时期信息的智能排序函数
smart_sort_by_period() {
    local file="$1"
    local period_order_file="$2"
    
    echo "正在对文件进行时期排序: $file"
    
    # 创建临时文件
    local tmp_file="${file}.tmp"
    
    awk -F'\t' -v period_file="$period_order_file" -v OFS='\t' '
    BEGIN {
        # 读取时期排序配置文件
        period_index = 1
        while ((getline period_line < period_file) > 0) {
            # 跳过注释行和空行
            if (period_line ~ /^#/ || period_line == "") continue
            # 去除前后空白并存储时期顺序
            gsub(/^[ \t]+|[ \t]+$/, "", period_line)
            period_order[period_line] = period_index++
        }
        close(period_file)
        
        # 默认时期排序（用于未在配置文件中定义的时期）
        default_period_order = 9999
    }
    
    # 函数：从列名中提取时期信息
    function extract_period_from_sample(sample_name) {
        # 匹配模式：品种-时期 (如 dllz-daf30, dmz-t4 等)
        if (match(sample_name, /-[a-zA-Z]*([0-9]+)/, parts)) {
            return parts[1]  # 返回数字部分
        }
        # 如果无法提取数字，尝试匹配完整的时期字符串
        if (match(sample_name, /-([a-zA-Z0-9]+)$/, parts)) {
            return parts[1]  # 返回-后面的整个字符串
        }
        return sample_name  # 如果都不匹配，返回原名称
    }
    
    # 函数：获取时期的排序权重
    function get_period_weight(period_str) {
        # 如果在配置文件中明确定义了时期顺序
        if (period_str in period_order) {
            return period_order[period_str]
        }
        
        # 尝试提取纯数字进行排序（对于daf30, t4等）
        if (match(period_str, /[0-9]+/, num_parts)) {
            return num_parts[0] + 0  # 转换为数字
        }
        
        # 默认排序：未定义的时期排在最后
        return default_period_order
    }
    
    # 处理标题行（第一行）
    NR == 1 {
        # 存储原始列信息
        delete original_columns
        delete sort_keys
        delete new_order
        
        # 第一列固定为CHROM_POS（索引1）
        original_columns[1] = $1
        sort_keys[1] = "00000000_CHROM_POS"  # 确保第一列在最前
        
        # 处理样本列（从第2列开始）
        for (i = 2; i <= NF; i++) {
            original_columns[i] = $i
            sample_name = $i
            
            # 从样本名中提取时期信息
            period_info = extract_period_from_sample(sample_name)
            period_weight = get_period_weight(period_info)
            
            # 生成排序键：权重_时期_样本名（确保数字正确排序）
            sort_keys[i] = sprintf("%08d_%s_%s", period_weight, period_info, sample_name)
        }
        
        # 初始化列顺序索引
        new_col_count = NF
        for (i = 1; i <= new_col_count; i++) {
            new_order[i] = i
        }
        
        # 对样本列进行排序（冒泡排序）
        for (i = 2; i < new_col_count; i++) {
            for (j = i + 1; j <= new_col_count; j++) {
                if (sort_keys[new_order[i]] > sort_keys[new_order[j]]) {
                    temp = new_order[i]
                    new_order[i] = new_order[j]
                    new_order[j] = temp
                }
            }
        }
        
        # 输出排序后的标题行
        printf "%s", original_columns[new_order[1]]
        for (i = 2; i <= new_col_count; i++) {
            printf "%s%s", OFS, original_columns[new_order[i]]
        }
        print ""
        next
    }
    
    # 处理数据行：按照新的列顺序输出
    {
        printf "%s", $new_order[1]
        for (i = 2; i <= NF; i++) {
            printf "%s%s", OFS, $new_order[i]
        }
        print ""
    }
    ' "$file" > "$tmp_file"
    
    # 替换原文件
    mv "$tmp_file" "$file"
    echo "✅ 时期排序完成: $file"
}

# 默认智能排序函数（备用）
enhanced_smart_sort() {
    local file="$1"
    local tmp_file="${file}.tmp"
    
    awk -F'\t' -v OFS='\t' '
    function extract_period_and_number(sample_name) {
        # 尝试提取品种-时期的数字部分
        if (match(sample_name, /-[a-zA-Z]*([0-9]+)$/, parts)) {
            return sprintf("%08d", parts[1])  # 数字补零对齐
        }
        # 如果无法提取，返回原样本名（排在最后）
        return "99999999_" sample_name
    }
    
    NR == 1 {
        # 存储列信息和排序键
        delete original_cols
        delete sort_keys
        delete new_order
        
        # 第一列固定
        original_cols[1] = $1
        sort_keys[1] = "00000000_CHROM_POS"
        
        # 处理样本列
        for (i = 2; i <= NF; i++) {
            original_cols[i] = $i
            sort_keys[i] = extract_period_and_number($i)
        }
        
        # 初始化顺序索引
        new_col_count = NF
        for (i = 1; i <= new_col_count; i++) {
            new_order[i] = i
        }
        
        # 排序样本列
        for (i = 2; i < new_col_count; i++) {
            for (j = i + 1; j <= new_col_count; j++) {
                if (sort_keys[new_order[i]] > sort_keys[new_order[j]]) {
                    temp = new_order[i]
                    new_order[i] = new_order[j]
                    new_order[j] = temp
                }
            }
        }
        
        # 输出排序后的标题
        printf "%s", original_cols[new_order[1]]
        for (i = 2; i <= new_col_count; i++) {
            printf "%s%s", OFS, original_cols[new_order[i]]
        }
        print ""
        next
    }
    
    # 处理数据行
    {
        printf "%s", $new_order[1]
        for (i = 2; i <= NF; i++) {
            printf "%s%s", OFS, $new_order[i]
        }
        print ""
    }
    ' "$file" > "$tmp_file"
    
    mv "$tmp_file" "$file"
    echo "✅ 智能排序完成: $file"
}

# 主排序逻辑
if [[ -n "$period_order_file" && -f "$period_order_file" ]]; then
    # 使用时期排序配置
    echo "使用时期排序文件: $period_order_file"
    
    for result_file in *_clean_ASE.csv *_merged_clean_ASE.csv; do
        if [[ -f "$result_file" ]]; then
            smart_sort_by_period "$result_file" "$period_order_file"
        fi
    done
else
    # 使用默认智能排序
    echo "使用默认智能排序"
    
    for result_file in *_clean_ASE.csv *_merged_clean_ASE.csv; do
        if [[ -f "$result_file" ]]; then
            enhanced_smart_sort "$result_file"
        fi
    done
fi

echo "智能排序完成！"
