# QuantASE Pipeline

&#x20;Quick Start

1\. Input Requirements

RNA VCF: SNP information called from RNA-seq data.

DNA VCF (Optional): Used to correct for genomic/mapping bias.

GFF3: Genome annotation file for gene mapping.

Period File (Optional): A text file with one sample name per line to specify the output column order.

2\. Running the Pipeline

Invoke the pipeline via controltwo.sh:

./controltwo.sh \\

&#x20; -r path/to/rna\_samples.vcf \\

&#x20; -o ./output\_results \\

&#x20; -g "gene\_id" \\

&#x20; -d path/to/dna\_genomic.vcf \\

&#x20; -z "Project\_Description" \\

&#x20; -p period\_order.txt

Parameters

Option	Description	Required

\-o	Path to the output directory	Yes

\-r	RNA-seq derived VCF file	Yes

\-g	Attribute name for Gene ID in GFF3 (e.g., ID or gene\_id)	Yes

\-d	DNA-seq VCF file for correction	No

\-p	Text file defining sample display order	No

\-z	Project annotation or remarks	No

Output Files

The results will be organized in the output directory:

\*\_clean\_ASE.csv: Filtered and corrected SNP-level ASE data.

\*\_gene\_ASE.csv: Aggregated ASE data at the gene level.

all\_combined\_gene.csv: The final integrated matrix, ready for visualization or WGCNA analysis.

&#x20;Contact \& Support

For bugs, feature requests, or questions, please open a GitHub Issue or contact amiao99@126.com.

