from Bio import SeqIO
import matplotlib.pyplot as plt
import numpy as np

fastq_file = "SRR36584168.fastq"

#I. Number of reads 
records = list(SeqIO.parse(fastq_file, "fastq"))
num_reads = len(records)
print("I. Number of reads:", num_reads)

#II. First read 
first = records[0]
print("\nII. First read")
print("Identifier:", first.id)
print("Sequence:", first.seq)
print("Quality:", first.letter_annotations["phred_quality"])

#III. Subsequence count 
subseq = "GCGATCAACTCGCTGG"
count_subseq = sum(str(rec.seq).count(subseq) for rec in records)
print("\nIII. Subsequence count:", count_subseq)

#IV. First 1000 reads 
SeqIO.write(records[:1000], "first_1000_reads.fastq", "fastq")
print("\nIV. First 1000 reads saved to first_1000_reads.fastq")

#V. Quality boxplot
qualities = np.concatenate(
    [rec.letter_annotations["phred_quality"] for rec in records]
)

plt.boxplot(qualities, vert=False)
plt.title("Read Quality Distribution")
plt.xlabel("Phred Quality Score")
plt.savefig("quality_boxplot.png")
plt.close()

#Read length density
lengths = [len(rec.seq) for rec in records]

plt.hist(lengths, bins=50, density=True)
plt.title("Read Length Distribution")
plt.xlabel("Read Length")
plt.ylabel("Density")
plt.savefig("read_length_density.png")
plt.close()

print("\nV–VI. Plots saved as PNG files")
