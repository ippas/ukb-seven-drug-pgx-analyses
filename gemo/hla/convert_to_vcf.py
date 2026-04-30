import pandas as pd

# Load participant genotype data
df = pd.read_csv("app62979-participant-hla.csv")
with open("app62979-ukb_hla_v2.txt", "r") as f:
    variants_line = f.readline().strip()

# Parse variant names
variants = variants_line.split('\t')

# Expand the comma-separated genotype string
genos = df.iloc[:, 1].str.split(",", expand=True)
genos.columns = variants[:genos.shape[1]]
genos.insert(0, "ID", df["participant.eid"])

# VCF Header
vcf_header = [
    "##fileformat=VCFv4.2",
    "##source=ukb_hla_conversion",
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(genos["ID"].astype(str))
]

# Safe rounding-to-genotype converter
def to_gt(val):
    try:
        v = float(val)
        rounded = int(v + 0.5)
        if rounded == 0:
            return "0/0"
        elif rounded == 1:
            return "0/1"
        elif rounded == 2:
            return "1/1"
        else:
            return "./."
    except:
        return "./."

# Write the VCF
with open("hla_output.vcf", "w") as f:
    for line in vcf_header:
        f.write(line + "\n")

    chrom = 6
    pos = 29941259
    for var in genos.columns[1:]:
        pos += 1
        row = [str(chrom), str(pos), var, "A", "T", ".", "PASS", ".", "GT"]
        row.extend([to_gt(x) for x in genos[var]])
        f.write("\t".join(row) + "\n")
