#!/bin/bash
set -euo pipefail

# ==================== 配置参数 ====================
INPUT_VCF="cohort.dp3.gq20.miss50.vcf.gz"   # 你的输入文件
OUTDIR="./"
THREADS=40

# 过滤阈值
MAF_SNP=0.05
MISS_SNP=0.1
MAF_INDEL=0.05
MISS_INDEL=0.1
# 顶刊子刊一般是MAF: --maf 0.05、个体缺失率: --mind 0.10、位点缺失率: --geno 0.10

# 需要排除的染色体名称（逗号分隔，不要空格）
# 请根据实际染色体名修改，例如：
# EXCLUDE_CHROMS="GWHJELV00000040.1,GWHJELV00000041.1,GWHJELV00000042.1"
EXCLUDE_CHROMS="GWHJELV00000034.1,GWHJELV00000035.1,GWHJELV00000042.1"   # 留空则不排除

# ==================== 准备工作 ====================
#mkdir -p ${OUTDIR}
#cd ${OUTDIR}
INPUT_VCF=$(realpath ${INPUT_VCF})
#
## 获取样本数并构建基础文件名
SAMPLE_NUM=$(bcftools query -l ${INPUT_VCF} | wc -l)
BASENAME="${SAMPLE_NUM}.dp3.gq20.miss50"
#echo "[$(date)] 开始处理: ${INPUT_VCF}"
#echo "[$(date)] 样本数: ${SAMPLE_NUM}, 基础文件名: ${BASENAME}"
#
## ==================== 1. 基础统计 ====================
#echo "[$(date)] 1. 基础统计..."
#bcftools stats --threads ${THREADS} ${INPUT_VCF} > ${BASENAME}.overall.stats.txt
#bcftools view -v snps --threads ${THREADS} ${INPUT_VCF} | bcftools stats - > ${BASENAME}.snp.stats.txt
#bcftools view -v indels --threads ${THREADS} ${INPUT_VCF} | bcftools stats - > ${BASENAME}.indel.stats.txt
#
## ==================== 2. 样本缺失率评估 ====================
#echo "[$(date)] 2. 计算样本缺失率..."
#vcftools --gzvcf ${INPUT_VCF} --missing-indv --out ${BASENAME}.imiss
#sort -k5,5nr ${BASENAME}.imiss.imiss | head -20 > ${BASENAME}.high_missing_samples.txt
#echo "  高缺失样本列表已保存至 ${BASENAME}.high_missing_samples.txt"

# ==================== 3. 分离双等位SNP和INDEL ====================
#echo "[$(date)] 3. 分离双等位SNP和INDEL..."
#bcftools view -v snps -m2 -M2 --threads ${THREADS} ${INPUT_VCF} -Oz -o ${BASENAME}.snp.biallelic.vcf.gz
#bcftools view -v indels -m2 -M2 --threads ${THREADS} ${INPUT_VCF} -Oz -o ${BASENAME}.indel.biallelic.vcf.gz

# ==================== 4a. 过滤SNP ====================
#echo "[$(date)] 4a. 过滤SNP (MAF>=${MAF_SNP}, F_MISSING<${MISS_SNP})..."
# 移除已有的 F_MISSING 定义
#bcftools annotate -x INFO/F_MISSING --threads ${THREADS} \
#    ${BASENAME}.snp.biallelic.vcf.gz \
#    -Oz -o ${BASENAME}.snp.no_fmissing.vcf.gz
# 重新计算 MAF 和 F_MISSING
#bcftools +fill-tags ${BASENAME}.snp.no_fmissing.vcf.gz \
#    --threads ${THREADS} -Oz -o ${BASENAME}.snp.tags.vcf.gz -- -t MAF,F_MISSING
# 过滤
#bcftools filter -i "MAF>=${MAF_SNP} && F_MISSING<${MISS_SNP}" --threads ${THREADS} \
#    ${BASENAME}.snp.tags.vcf.gz -Oz -o ${BASENAME}.snp.maf${MAF_SNP}.miss${MISS_SNP}.vcf.gz

# ==================== 4b. 过滤INDEL ====================
#echo "[$(date)] 4b. 过滤INDEL (MAF>=${MAF_INDEL}, F_MISSING<${MISS_INDEL})..."
#bcftools annotate -x INFO/F_MISSING --threads ${THREADS} \
#    ${BASENAME}.indel.biallelic.vcf.gz \
#    -Oz -o ${BASENAME}.indel.no_fmissing.vcf.gz
#bcftools +fill-tags ${BASENAME}.indel.no_fmissing.vcf.gz \
#    --threads ${THREADS} -Oz -o ${BASENAME}.indel.tags.vcf.gz -- -t MAF,F_MISSING
#bcftools filter -i "MAF>=${MAF_INDEL} && F_MISSING<${MISS_INDEL}" --threads ${THREADS} \
#    ${BASENAME}.indel.tags.vcf.gz -Oz -o ${BASENAME}.indel.maf${MAF_INDEL}.miss${MISS_INDEL}.vcf.gz

# ==================== 5. 合并SNP和INDEL ====================
#echo "[$(date)] 5. 合并SNP和INDEL..."
MERGED_NAME="${BASENAME}.snp.maf${MAF_SNP}.miss${MISS_SNP}.indel.maf${MAF_INDEL}.miss${MISS_INDEL}.vcf.gz"
#bcftools index ${BASENAME}.indel.maf${MAF_INDEL}.miss${MISS_INDEL}.vcf.gz
#bcftools index ${BASENAME}.snp.maf${MAF_SNP}.miss${MISS_SNP}.vcf.gz
#bcftools concat -a --threads ${THREADS} \
#    ${BASENAME}.snp.maf${MAF_SNP}.miss${MISS_SNP}.vcf.gz \
#    ${BASENAME}.indel.maf${MAF_INDEL}.miss${MISS_INDEL}.vcf.gz \
#    -Oz -o ${MERGED_NAME}
#tabix -p vcf ${MERGED_NAME}

# ==================== 6. 排除指定染色体 ====================
#if [ -n "${EXCLUDE_CHROMS}" ]; then
#    echo "[$(date)] 6. 排除染色体: ${EXCLUDE_CHROMS}"
    FINAL_VCF="${BASENAME}.snp.maf${MAF_SNP}.miss${MISS_SNP}.indel.maf${MAF_INDEL}.miss${MISS_INDEL}.autosomes.vcf.gz"
#    bcftools view -t ^${EXCLUDE_CHROMS} --threads ${THREADS} \
#        ${MERGED_NAME} \
#        -Oz -o ${FINAL_VCF}
#    tabix -p vcf ${FINAL_VCF}
#else
#    echo "[$(date)] 6. 未指定要排除的染色体，跳过此步骤。"
#    FINAL_VCF=${MERGED_NAME}
#fi

# ==================== 7. 生成变异类型注释文件 ====================
#echo "[$(date)] 7. 生成变异类型注释文件..."
#bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%TYPE\n' ${FINAL_VCF} > ${FINAL_VCF%.vcf.gz}.variant_type.txt

# ==================== 8. 处理半缺失并统计缺失率 ====================
#echo "[$(date)] 8. 处理半缺失基因型并统计缺失率..."

# 检查 FINAL_VCF 是否已定义
#if [ -z "${FINAL_VCF:-}" ]; then
#    echo "错误：FINAL_VCF 未定义，请检查前面的步骤。"
#    exit 1
#fi

# 定义半缺失处理后的 VCF 文件名
FINAL_VCF_NO_HALF="${FINAL_VCF%.vcf.gz}.no_half.vcf.gz"

# 使用 bcftools +setGT 将所有含 "." 的基因型（半缺失）设为完全缺失 ./. 
# 表达式 GT~"\." 会匹配 0/.、./1、1/. 等，同时也会匹配 ./.（无影响）
#bcftools +setGT ${FINAL_VCF} \
#    -Oz -o ${FINAL_VCF_NO_HALF} \
#    -- -t q -n . -i 'GT~"\."'

#tabix -p vcf ${FINAL_VCF_NO_HALF}

# 简单的填充建议（阈值可自行调整）
#if awk -v a="${avg_site_miss}" -v b="${avg_indv_miss}" 'BEGIN {exit !(a>0.2 || b>0.3)}'; then
#    echo ">>> 缺失率较高，建议进行自填充（如 STITCH）后再进行下游分析。"
#else
#    echo ">>> 缺失率在可接受范围内，可直接用于下游分析。"
#fi
#echo ""

# 卡位点缺失率0.1
#bcftools filter -i "MAF>=0.05 && F_MISSING<0.1" --threads ${THREADS} \
#    347.dp3.gq20.miss50.snp.maf0.05.miss0.1.indel.maf0.05.miss0.2.autosomes.no_half.vcf.gz \
#    -Oz -o 347.dp3.gq20.miss50.maf0.05.miss0.1.autosomes.vcf.gz
#bcftools index 347.dp3.gq20.miss50.maf0.05.miss0.1.autosomes.vcf.gz

# ---------- 统计位点缺失率 ----------
#vcftools --gzvcf 347.dp3.gq20.miss50.maf0.05.miss0.1.autosomes.vcf.gz \
#         --missing-site \
#         --out 347.dp3.gq20.miss50.maf0.05.miss0.1.autosomes

# ---------- 统计个体缺失率 ----------
#vcftools --gzvcf 347.dp3.gq20.miss50.maf0.05.miss0.1.autosomes.vcf.gz \
#         --missing-indv \
#         --out 347.dp3.gq20.miss50.maf0.05.miss0.1.autosomes


# ==================== 9. 转换为PLINK格式 ====================
#echo "[$(date)] 9. 转换为PLINK格式..."
#FINAL_VCF_NO_HALF=347.dp3.gq20.miss50.maf0.05.miss0.1.autosomes.vcf.gz
#PLINK_PREFIX="${FINAL_VCF_NO_HALF%.vcf.gz}"
#plink --vcf ${FINAL_VCF_NO_HALF} \
#      --make-bed \
#      --out ${PLINK_PREFIX} \
#      --allow-extra-chr \
#      --double-id \
#      --vcf-half-call m \
#      --threads ${THREADS}


#================添加性别============
plink --bfile 347.dp3.gq20.miss50.maf0.05.miss0.1.autosomes \
      --update-sex sex.tsv \
            --make-bed \
                  --out 347.dp3.gq20.miss50.maf0.05.miss0.1.autosomes.sex \
                        --allow-extra-chr \
                              --threads 40 \
                              --chr-set 40

# ==================== 10. LD剪枝 ====================
PLINK_PREFIX=347.dp3.gq20.miss50.maf0.05.miss0.1.autosomes.sex
plink --bfile ${PLINK_PREFIX} \
      --indep-pairwise 50 5 0.2 \
      --out ${PLINK_PREFIX}.ld_pruned \
      --allow-extra-chr \
      --threads ${THREADS} \
      --chr-set 40

## ==================== 11. PCA分析 ====================
echo "[$(date)] 11. PCA分析..."
plink --bfile ${PLINK_PREFIX} \
      --extract ${PLINK_PREFIX}.ld_pruned.prune.in \
      --pca 10 \
      --out ${PLINK_PREFIX}.pca \
      --allow-extra-chr \
      --threads ${THREADS} \
      --chr-set 40
#
##plink --bfile --extract --allow-extra-chr --threads 40 --out  
#
## ==================== 12. 最终统计 ====================
#echo "[$(date)] 12. 最终统计..."
#bcftools stats --threads ${THREADS} ${FINAL_VCF_NO_HALF} > ${FINAL_VCF_NO_HALF%.vcf.gz}.final.stats.txt
#
#echo "============================================"
#echo "处理完成！"
#echo "PLINK文件前缀: $(pwd)/${PLINK_PREFIX}"
#echo "PCA结果: $(pwd)/${PLINK_PREFIX}.pca.eigenvec"
#echo "============================================"


############## 重命名染色体
INPUT_VCF=347.dp3.gq20.miss50.maf0.05.miss0.1.autosomes.vcf.gz
#bcftools annotate --rename-chrs rename_chrs.txt \
#    --threads 40 \
#    ${INPUT_VCF} \
#    -Oz -o 347.dp3.gq20.miss50.maf0.05.miss0.1.autosomes.renamed.vcf.gz

# 重新建立索引
#tabix -p vcf 347.dp3.gq20.miss50.maf0.05.miss0.1.autosomes.renamed.vcf.gz


########### 重建唯一ID
#bcftools annotate --set-id '%CHROM\_%POS\_%REF\_%ALT' \
#    --threads 40 \
#    347.dp3.gq20.miss50.maf0.05.miss0.1.autosomes.renamed.vcf.gz \
#    -Oz -o 347.dp3.gq20.miss50.maf0.05.miss0.1.autosomes.renamed.uniqID.vcf.gz

#tabix -p vcf 347.dp3.gq20.miss50.maf0.05.miss0.1.autosomes.renamed.uniqID.vcf.gz

# 验证 ID 唯一性
#bcftools query -f '%ID\n' 347.dp3.gq20.miss50.maf0.05.miss0.1.autosomes.renamed.uniqID.vcf.gz | sort | uniq -d | wc -l
# 应输出 0



########## 转化为plink格式
#plink --vcf 347.dp3.gq20.miss50.maf0.05.miss0.1.autosomes.renamed.uniqID.vcf.gz \
#      --make-bed \
#      --out 347.dp3.gq20.miss50.maf0.05.miss0.1.autosomes \
#      --allow-extra-chr \
#      --double-id \
#      --threads 40 \
#      --chr-set 40
