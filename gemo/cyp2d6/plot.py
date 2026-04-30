import pysam
import io
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# Your provided VCF data as a multi-line string
vcf_data = """
##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="All filters passed">
##INFO=<ID=DIPLOTYPE_INFO,Number=1,Type=String,Description="Placeholder for general diplotype info (not per-sample)">
##INFO=<ID=COMMENT_INFO,Number=1,Type=String,Description="Placeholder for general comment info (not per-sample)">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dosage of ALT allele">
##contig=<ID=chr22,length=51304566>
#CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO    FORMAT  1266382 3046095 2586989 5670845 1618574 3970641 4853884 5042613 2779086 2033698 5733758 3983399 4110536 3759756 2892068 2365316 2673491 5045246 4539362 42
chr22   42126499        .       A       G       .       PASS    .       GT:DS   0/1:0.5 0/1:0.5 0/1:0.5 0/1:0.5 0/1:0.5 0/1:0.75        0/1:1   0/1:1   0/1:1   0/1:0.5 0/1:0   0/1:0   0/1:1   0/1:0.5 0/1:1   0/1:1   0/1:0.5 0/1:0.5 0/1:1   0/1:1   0/1:0.5 0/1:0.25        0/1:1
"""

# Use StringIO to simulate a file for pysam to read from memory
vcf_in_memory = io.StringIO(vcf_data)

# Open the VCF data using pysam
vcf_reader = pysam.VariantFile(vcf_in_memory)

# Extract dosages and handle missing data
dosages = []
missing_count = 0
total_samples = 0

for record in vcf_reader: # In this VCF, there's only one record (variant)
    for sample_name in record.samples:
        total_samples += 1
        sample_data = record.samples[sample_name]

        # Check if 'DS' field exists and its value is not None (pysam's representation for missing)
        if 'DS' in sample_data and sample_data['DS'] is not None:
            dosages.append(sample_data['DS'])
        else:
            # If 'DS' is missing or explicitly '.' in VCF, it will be None in pysam
            missing_count += 1

# Calculate missing data proportion
missing_proportion = missing_count / total_samples if total_samples > 0 else 0
present_count = total_samples - missing_count

# Convert extracted dosages to a numpy array for numerical operations
dosages_array = np.array(dosages)

# Define histogram bins as requested: 0.5 per bucket, extending up to 2.5
# This will create bins: [0.0, 0.5), [0.5, 1.0), [1.0, 1.5), [1.5, 2.0), [2.0, 2.5)
# np.arange(start, stop, step) excludes 'stop', so 2.51 ensures 2.5 is included as a bin edge
bins = np.arange(0, 2.51, 0.5)

# Calculate histogram counts
hist_counts, _ = np.histogram(dosages_array, bins=bins)

# Prepare labels for the histogram bins
# Example: [0.0-0.5), [0.5-1.0), etc.
bin_labels = [f"[{bins[i]}-{bins[i+1]})" for i in range(len(bins)-1)]
# If you want the very last bin to be inclusive of its upper bound (e.g., if it's the theoretical maximum)
# uncomment the line below and adjust the `bins` creation if 2.5 is truly the maximum.
# For dosages capped at 2.0, values of 2.0 will fall into [2.0-2.5) bin as designed.
# bin_labels[-1] = f"[{bins[-2]}-{bins[-1]}]"


# --- Plotting the Histogram of Dosages ---
plt.figure(figsize=(10, 6))
plt.bar(bin_labels, hist_counts, width=0.4, align='center', edgecolor='black', color='skyblue')
plt.xlabel("Dosage Bins", fontsize=12)
plt.ylabel("Number of Samples", fontsize=12)
plt.title("Histogram of Allele Dosages", fontsize=14)
plt.xticks(rotation=45, ha="right", fontsize=10)
plt.yticks(fontsize=10)
plt.grid(axis='y', linestyle='--', alpha=0.7)
plt.tight_layout() # Adjust layout to prevent labels from overlapping
plt.show()

# --- Plotting the Pie Chart of Missing Data Proportion ---
labels = ['Present Data', 'Missing Data']
sizes = [present_count, missing_count]
colors = ['#66b3ff', '#ff9999'] # Blue for present, red/pink for missing
explode = (0, 0.1)  # "Explode" the missing slice for emphasis if it exists

plt.figure(figsize=(8, 8))
# autopct formats the percentage value on the slices
plt.pie(sizes, explode=explode, labels=labels, colors=colors, autopct='%1.1f%%',
        shadow=True, startangle=140)
plt.title(f"Proportion of Missing Dosage Data (Total Samples: {total_samples})", fontsize=14)
plt.axis('equal')  # Ensures the pie chart is circular.
plt.show()

# --- Print Summary Data ---
print("\n--- Dosage Histogram Data ---")
for i in range(len(bin_labels)):
    print(f"{bin_labels[i]}: {hist_counts[i]} samples")

print("\n--- Missing Data Summary ---")
print(f"Total Samples Processed: {total_samples}")
print(f"Samples with Present Dosages: {present_count}")
print(f"Samples with Missing Dosages: {missing_count}")
print(f"Proportion of Missing Data: {missing_proportion:.2%}")
