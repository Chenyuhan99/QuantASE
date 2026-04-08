#!/bin/bash

# 默认值设置
dna_vcf=""
period_file=""
output_dir=""
zhushi=""
gene_id=""
rna_vcf=""

# 显示使用说明
usage() {
    echo "用法: $0 [OPTIONS]"
    echo "选项:"
    echo "  -o DIR     输出目录 (必需)"
    echo "  -z STRING  注释信息"
    echo "  -g STRING  基因ID"
    echo "  -r FILE    RNA VCF文件 (必需)"
    echo "  -d FILE    DNA VCF文件 (可选)"
    echo "  -p FILE    时期排序文件 (可选)"
    echo "示例:"
    echo "  $0 -o /path/to/output -z \"注释信息\" -g gene123 -r rna.vcf -d dna.vcf -p period.txt"
    exit 1
}

# 使用 getopts 处理带标识的参数
while getopts ":o:z:g:r:d:p:" opt; do
    case $opt in
        o)
            output_dir="$OPTARG"
            echo "指定了输出目录: $output_dir"
            ;;
        z)
            zhushi="$OPTARG"
            echo "指定了注释信息: $zhushi"
            ;;
        g)
            gene_id="$OPTARG"
            echo "指定了基因ID: $gene_id"
            ;;
        r)
            rna_vcf="$OPTARG"
            echo "指定了RNA VCF文件: $rna_vcf"
            ;;
        d)
            dna_vcf="$OPTARG"
            echo "指定了DNA VCF文件: $dna_vcf"
            ;;
        p)
            period_file="$OPTARG"
            echo "指定了时期排序文件: $period_file"
            ;;
        :)
            echo "错误: 选项 -$OPTARG 需要一个参数。" >&2
            usage
            ;;
        \?)
            echo "错误: 不认识的选项 -$OPTARG" >&2
            usage
            ;;
    esac
done

# 移除已处理的选项
shift $((OPTIND-1))

# 检查必需的参数
if [[ -z "$output_dir" || -z "$rna_vcf" ]]; then
    echo "错误: 输出目录(-o)和RNA VCF文件(-r)是必需参数" >&2
    usage
fi

# 检查输出目录是否存在
if [[ ! -d "$output_dir" ]]; then
    echo "创建输出目录: $output_dir"
    mkdir -p "$output_dir" || { echo "无法创建目录: $output_dir"; exit 1; }
fi

# 检查RNA文件是否存在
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
if [[ -n "$period_file" ]]; then
    if [[ ! -f "$period_file" ]]; then
        echo "错误: 时期排序文件不存在: $period_file"
        exit 1
    fi
    echo "检测到时期排序文件，将按照指定顺序排列结果列"
else
    echo "未提供时期排序文件，将使用默认智能排序"
fi

# 确保01_ASE.sh有执行权限
chmod +x ./01_ASE.sh

# 根据提供的参数组合调用01_ASE.sh
if [[ -n "$dna_vcf" && -n "$period_file" ]]; then
    # 同时有DNA文件和时期排序文件
    echo "执行完整的DNA-RNA ASE分析流程（带时期排序）"
    ./01_ASE.sh -p "$period_file" -d "$dna_vcf" "$output_dir" "$rna_vcf"
elif [[ -n "$dna_vcf" ]]; then
    # 只有DNA文件
    echo "执行完整的DNA-RNA ASE分析流程"
    ./01_ASE.sh -d "$dna_vcf" "$output_dir" "$rna_vcf"
elif [[ -n "$period_file" ]]; then
    # 只有时期排序文件
    echo "执行RNA-only ASE分析（带时期排序）"
    ./01_ASE.sh -p "$period_file" "$output_dir" "$rna_vcf"
else
    # 只有必需参数
    echo "执行基本的RNA-only ASE分析"
    ./01_ASE.sh "$output_dir" "$rna_vcf"
fi

# 检查01_ASE.sh是否执行成功
if [ $? -ne 0 ]; then
    echo "错误: 01_ASE.sh 执行失败"
    exit 1
fi

# 执行R脚本（如果提供了相应参数）
echo "执行R脚本分析..."

if [[ -n "$zhushi" && -n "$gene_id" ]]; then
    Rscript 02_ASEGs.R "$output_dir" "$zhushi" "$gene_id"
elif [[ -n "$zhushi" ]]; then
    Rscript 02_ASEGs.R "$output_dir" "$zhushi" ""
else
    echo "跳过02_ASEGs.R执行（未提供注释信息或基因ID）"
fi

Rscript 03_ASE.R "$output_dir"

echo "所有处理完成！"
