import pandas as pd
from pathlib import Path
import itertools

SPECIES_INFO = "species_info.txt"
DOWNLOAD_SH = "./scripts/download_from_ncbi.sh"
XPXM_SH = "./scripts/XP_XM_map.sh"
CONVERT_SH = "./scripts/convert_XPXM.sh"

DOCKER = "sudo docker"   # or "docker"
DOCKER_USER = "-u $(id -u):$(id -g)"
JCVI_IMAGE = "eunsun0427/jcvi_last:latest"

# ------------------------------------------------------------------
# 1. Check required files
# ------------------------------------------------------------------
if not Path(SPECIES_INFO).exists():
    raise FileNotFoundError(f"[ERROR] Missing input file: {SPECIES_INFO}")

for p in [DOWNLOAD_SH, XPXM_SH, CONVERT_SH]:
    if not Path(p).exists():
        raise FileNotFoundError(f"[ERROR] Missing script: {p}")

# ------------------------------------------------------------------
# 2. Load species info table
# Expected columns: species, name, genome
# ------------------------------------------------------------------
df = pd.read_csv(SPECIES_INFO, sep="\t")

required_cols = {"species", "name", "genome"}
missing = required_cols - set(df.columns)
if missing:
    raise ValueError(f"[ERROR] species_info.txt missing required columns: {sorted(missing)}")

acc = dict(zip(df["name"], df["genome"]))
names = df["name"].tolist()
pairs = list(itertools.combinations(names, 2))

# Derived wildcard value (acc with '.' -> '_')
acc_under_map = {n: acc[n].replace(".", "_") for n in names}

# ------------------------------------------------------------------
# 3. Final targets
# ------------------------------------------------------------------
targets = []

for name in names:
    targets.extend([
        f"data/jcvi_input/{name}.bed",
        f"data/jcvi_input/{name}.orig.cds",
        f"data/jcvi_input/{name}.cds",
    ])

for a, b in pairs:
    targets.append(f"data/jcvi_output/.done.{a}.{b}")

rule all:
    input:
        targets

# ------------------------------------------------------------------
# 4. Download genome data for each species (+ XP_XM map)
# ------------------------------------------------------------------
rule download_one_species:
    output:
        done="data/{name}.{acc_under}/.done_download",
        gff="data/{name}.{acc_under}/genomic.gff",
        cds="data/{name}.{acc_under}/cds_from_genomic.fna",
        xpxm="data/{name}.{acc_under}/{name}.XP_XM.tsv",
    params:
        genome=lambda wc: acc[wc.name],
        script=DOWNLOAD_SH,
        xpxm_script=XPXM_SH,
    log:
        "logs/download_one_species/{name}.{acc_under}.log"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname {log})"
        mkdir -p "$(dirname {output.done})"

        bash {params.script} {params.genome} {wildcards.name} > {log} 2>&1

        test -s {output.gff}
        test -s {output.cds}

        bash {params.xpxm_script} {output.gff} {output.xpxm} >> {log} 2>&1
        test -s {output.xpxm}

        touch {output.done}
        """

# ------------------------------------------------------------------
# 5. JCVI input format + convert XP->XM
# ------------------------------------------------------------------
rule jcvi_format_inputs:
    input:
        done=lambda wc: f"data/{wc.name}.{acc_under_map[wc.name]}/.done_download",
        gff=lambda wc: f"data/{wc.name}.{acc_under_map[wc.name]}/genomic.gff",
        cds=lambda wc: f"data/{wc.name}.{acc_under_map[wc.name]}/cds_from_genomic.fna",
        map=lambda wc: f"data/{wc.name}.{acc_under_map[wc.name]}/{wc.name}.XP_XM.tsv"
    output:
        bed="data/jcvi_input/{name}.bed",
        cds="data/jcvi_input/{name}.orig.cds",
        cds_new="data/jcvi_input/{name}.cds"
    log:
        "logs/jcvi_format_{name}.log"
    params:
        gff_type="mRNA",
        gff_key="Name",
        script=CONVERT_SH
    shell:
        r"""
        set -euo pipefail
        mkdir -p data/jcvi_input logs

        {DOCKER} run --rm {DOCKER_USER} \
          -v "$(pwd)":/work -w /work \
          {JCVI_IMAGE} \
          bash -c '
            python -m jcvi.formats.gff bed \
              --type={params.gff_type} --key={params.gff_key} \
              {input.gff} -o {output.bed}

            python -m jcvi.formats.fasta format \
              {input.cds} {output.cds}
          ' 2>&1 | tee {log}

        bash {params.script} {output.cds} {input.map} >> {log} 2>&1

        test -s {output.bed}
        test -s {output.cds}
        test -s {output.cds_new}
        """

# ------------------------------------------------------------------
# 6. pairwise_comparison
# ------------------------------------------------------------------
rule jcvi_pairwise_ortholog:
    input:
        bed1="data/jcvi_input/{sp1}.bed",
        bed2="data/jcvi_input/{sp2}.bed",
        cds1="data/jcvi_input/{sp1}.cds",
        cds2="data/jcvi_input/{sp2}.cds",
    output:
        done="data/jcvi_output/.done.{sp1}.{sp2}"
    log:
        "logs/ortholog/{sp1}.{sp2}.log"
    params:
        outdir=lambda wc: f"data/jcvi_output/{wc.sp1}.{wc.sp2}"
    shell:
        r"""
        set -euo pipefail

        mkdir -p {params.outdir}
        mkdir -p data/jcvi_output
        mkdir -p "$(dirname {log})"

        (
          cd {params.outdir}

          ln -sf ../../jcvi_input/{wildcards.sp1}.bed .
          ln -sf ../../jcvi_input/{wildcards.sp1}.cds .
          ln -sf ../../jcvi_input/{wildcards.sp2}.bed .
          ln -sf ../../jcvi_input/{wildcards.sp2}.cds .

          {DOCKER} run --rm {DOCKER_USER} \
            -v "$(pwd)/../../..":/work \
            -w /work/data/jcvi_output/{wildcards.sp1}.{wildcards.sp2} \
            {JCVI_IMAGE} \
            bash -c '
              set -euo pipefail

              python -m jcvi.compara.catalog ortholog \
                {wildcards.sp1} {wildcards.sp2} \
                --cscore=0.99 \
                --no_strip_names

              python -m jcvi.graphics.dotplot \
                {wildcards.sp1}.{wildcards.sp2}.anchors

              mv {wildcards.sp1}.{wildcards.sp2}.pdf \
                 {wildcards.sp1}.{wildcards.sp2}.filtered.pdf
            '
        ) 2>&1 | tee {log}

        find {params.outdir} -maxdepth 1 -type f -name "{wildcards.sp1}.{wildcards.sp2}*" \
          -exec cp -f {{}} data/jcvi_output/ \;

        test -s data/jcvi_output/{wildcards.sp1}.{wildcards.sp2}.anchors
        test -s data/jcvi_output/{wildcards.sp1}.{wildcards.sp2}.filtered.pdf

        touch {output.done}
        """