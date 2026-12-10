#!/usr/bin/env python3
"""Matched tumor-normal WGS somatic SNV/indel research pipeline."""
import subprocess
from pathlib import Path
import pandas as pd
import pysam
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

THREADS = 16
REF = Path('reference/GRCh38.fa')
DBSNP = Path('reference/dbsnp.vcf.gz')
INDELS = Path('reference/known_indels.vcf.gz')
GERMLINE = Path('reference/germline_resource.vcf.gz')
PON = Path('reference/panel_of_normals.vcf.gz')
# Common biallelic SNPs with population AF for contamination estimation.
COMMON = Path('reference/common_snps.vcf.gz')
OUT = Path('results')
SAMPLES = {s: [Path(f'data/{s.lower()}_R{i}.fastq.gz') for i in (1, 2)] for s in ('Tumor', 'Normal')}

def run(*args):
    cmd = list(map(str, args))
    print('+', ' '.join(cmd), flush=True)
    subprocess.run(cmd, check=True)

def main():
    for p in [REF, DBSNP, INDELS, GERMLINE, PON, COMMON, *sum(SAMPLES.values(), [])]:
        if not p.is_file():
            raise FileNotFoundError(p)
    qc, bam, var, ann, plots = [OUT / x for x in ('qc', 'bam', 'variants', 'annotation', 'plots')]
    for p in (qc, bam, var, ann, plots):
        p.mkdir(parents=True, exist_ok=True)

    # STEP 01: Reference indexing
    if not all(Path(str(REF) + x).exists() for x in ('.amb','.ann','.bwt','.pac','.sa')):
        run('bwa', 'index', REF)
    if not Path(str(REF)+'.fai').exists():
        run('samtools', 'faidx', REF)
    if not REF.with_suffix('.dict').exists():
        run('gatk', 'CreateSequenceDictionary', '-R', REF, '-O', REF.with_suffix('.dict'))
    # STEP 02: Quality control
    run('fastqc', '-t', THREADS, '-o', qc, *sum(SAMPLES.values(), []))
    run('multiqc', qc, '-o', qc, '--force')
    processed = {}
    for sample, reads in SAMPLES.items():
        # STEPS 03–04: Alignment, sorting and indexing
        sorted_bam = bam / f'{sample}.sorted.bam'
        rg = f'@RG\\tID:{sample}\\tSM:{sample}\\tPL:ILLUMINA\\tLB:{sample}\\tPU:{sample}'
        with subprocess.Popen(['bwa','mem','-t',str(max(1,THREADS//2)),'-R',rg,str(REF),*map(str,reads)], stdout=subprocess.PIPE) as proc:
            result = subprocess.run(['samtools','sort','-@',str(max(1,THREADS//2-1)),'-o',str(sorted_bam),'-'], stdin=proc.stdout)
            proc.stdout.close()
            if proc.wait() or result.returncode:
                raise RuntimeError('Alignment/sorting failed')
        run('samtools','index',sorted_bam)
        # STEP 05: Duplicate marking
        dedup = bam / f'{sample}.dedup.bam'
        run('gatk','MarkDuplicates','-I',sorted_bam,'-O',dedup,'-M',bam/f'{sample}.metrics.txt','--CREATE_INDEX','true')
        # STEP 06: BQSR
        table = bam / f'{sample}.recal.table'
        recal = bam / f'{sample}.recal.bam'
        run('gatk','BaseRecalibrator','-R',REF,'-I',dedup,'--known-sites',DBSNP,'--known-sites',INDELS,'-O',table)
        run('gatk','ApplyBQSR','-R',REF,'-I',dedup,'--bqsr-recal-file',table,'-O',recal)
        run('samtools','index',recal)
        processed[sample] = recal
    # STEP 07: Somatic variant calling
    raw = var/'somatic.raw.vcf.gz'
    f1r2 = var/'f1r2.tar.gz'
    run('gatk','Mutect2','-R',REF,'-I',processed['Tumor'],'-I',processed['Normal'],'-normal','Normal','--germline-resource',GERMLINE,'--panel-of-normals',PON,'--native-pair-hmm-threads',THREADS,'--f1r2-tar-gz',f1r2,'-O',raw)
    # STEP 08: Contamination estimation
    for sample, path in processed.items():
        run('gatk','GetPileupSummaries','-I',path,'-V',COMMON,'-L',COMMON,'-O',var/f'{sample}.pileups.table')
    contam, segments = var/'contamination.table', var/'segments.table'
    run('gatk','CalculateContamination','-I',var/'Tumor.pileups.table','-matched',var/'Normal.pileups.table','-O',contam,'--tumor-segmentation',segments)
    # STEP 09: Orientation artifact modeling
    orientation = var/'orientation.tar.gz'
    run('gatk','LearnReadOrientationModel','-I',f1r2,'-O',orientation)
    # STEP 10: Filtering
    filtered = var/'somatic.filtered.vcf.gz'
    run('gatk','FilterMutectCalls','-R',REF,'-V',raw,'--contamination-table',contam,'--tumor-segmentation',segments,'--ob-priors',orientation,'-O',filtered)
    # STEP 11: PASS extraction
    passed = var/'somatic.pass.vcf.gz'
    run('bcftools','view','-f','PASS','-Oz','-o',passed,filtered)
    run('bcftools','index','-f','-t',passed)
    # STEP 12: Annotation (requires compatible local VEP cache)
    run('vep','--input_file',passed,'--output_file',ann/'somatic_annotated.tsv','--species','homo_sapiens','--assembly','GRCh38','--cache','--offline','--fasta',REF,'--symbol','--canonical','--biotype','--hgvs','--sift','b','--polyphen','b','--af','--tab','--fork',min(8,THREADS),'--force_overwrite')
    # STEP 13: Extract allele-level variant data
    rows = []
    with pysam.VariantFile(str(passed)) as vcf:
        for rec in vcf:
            tumor, normal = rec.samples['Tumor'], rec.samples['Normal']
            for i, alt in enumerate(rec.alts or ()):
                ref = rec.ref
                kind = 'Other' if alt.startswith('<') or alt == '*' else 'SNV' if len(ref)==len(alt)==1 else 'Insertion' if len(ref)<len(alt) else 'Deletion' if len(ref)>len(alt) else 'Complex'
                def allele(sample, key, idx):
                    values = sample.get(key)
                    return values[idx] if values is not None and idx < len(values) else None
                rows.append([rec.chrom,rec.pos,ref,alt,kind,tumor.get('DP'),normal.get('DP'),allele(tumor,'AD',i+1),allele(normal,'AD',i+1),allele(tumor,'AF',i)])
    df = pd.DataFrame(rows, columns=['Chromosome','Position','Reference','Alternative','Variant_Type','Tumor_Depth','Normal_Depth','Tumor_Alt_Reads','Normal_Alt_Reads','VAF'])
    df.to_csv(var/'somatic_variants.csv',index=False)
    # STEP 14: VAF analysis
    fig, ax = plt.subplots(figsize=(8,5))
    ax.hist(df.VAF.dropna(),bins=50,range=(0,1)); ax.set(xlabel='VAF',ylabel='Count',title='Variant allele frequency')
    fig.tight_layout(); fig.savefig(plots/'vaf_distribution.png',dpi=300); plt.close(fig)
    # STEP 15: Six-class mutation spectrum
    comp = str.maketrans('ACGT','TGCA')
    classes = ['C>A','C>G','C>T','T>A','T>C','T>G']
    substitutions = []
    for ref, alt in df.loc[df.Variant_Type=='SNV',['Reference','Alternative']].itertuples(index=False,name=None):
        if ref in 'AG': ref, alt = ref.translate(comp), alt.translate(comp)
        substitutions.append(f'{ref}>{alt}')
    counts = pd.Series(substitutions,dtype=str).value_counts().reindex(classes,fill_value=0)
    counts.to_csv(var/'mutation_spectrum.csv',header=['Count'])
    # STEP 16: Visualization and reporting
    for series, name, title in [(counts,'mutation_spectrum','Somatic mutation spectrum'),(df.Variant_Type.value_counts().reindex(['SNV','Insertion','Deletion','Complex','Other'],fill_value=0),'variant_distribution','Somatic variant distribution')]:
        fig, ax = plt.subplots(figsize=(8,5)); series.plot.bar(ax=ax,rot=0); ax.set(title=title,ylabel='Count'); fig.tight_layout(); fig.savefig(plots/f'{name}.png',dpi=300); plt.close(fig)
    (OUT/'summary.txt').write_text(f'PASS variant alleles: {len(df)}\n'+df.Variant_Type.value_counts().to_string()+'\n')
    print('Analysis completed:', OUT)

if __name__ == '__main__':
    main()
