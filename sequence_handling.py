
from pathlib import Path
folder = Path(__file__).parent
fasta_file = folder / "public_dataset.fasta.txt"
output_file = folder / "output.txt"

sequences = {}
with open(fasta_file, "r") as file:
    sequence_id = None
    sequence_parts = []

    for line in file:
        line = line.strip()

        if not line:
            continue

        if line.startswith(">"):
            if sequence_id is not None:
                sequences[sequence_id] = "".join(sequence_parts).upper()

            sequence_id = line[1:].strip()
            sequence_parts = []

        else:
            sequence_parts.append(line)

    if sequence_id is not None:
        sequences[sequence_id] = "".join(sequence_parts).upper()

report = []

report.append("BIOINFORMATICS SEQUENCE ANALYSIS")
report.append("=" * 40)

for name, sequence in sequences.items():

    length = len(sequence)

    a = sequence.count("A")
    t = sequence.count("T")
    g = sequence.count("G")
    c = sequence.count("C")

    gc_content = ((g + c) / length) * 100 if length > 0 else 0

    report.append("")
    report.append("Sequence ID: " + name)
    report.append("Sequence length: " + str(length))
    report.append("A count: " + str(a))
    report.append("T count: " + str(t))
    report.append("G count: " + str(g))
    report.append("C count: " + str(c))
    report.append("GC content: " + str(round(gc_content, 2)) + "%")
with open(output_file, "w") as file:
    file.write("\n".join(report))
print("\n".join(report))
print("\nReport saved successfully!")
A_count = sequence.count("A")
T_count = sequence.count("T")
G_count = sequence.count("G")
C_count = sequence.count("C")

at_count = A_count + T_count
at_content = (at_count / len(sequence)) * 100

gc_count = G_count + C_count

print("AT count:", at_count)
print("AT content:", round(at_content, 2), "%")
print("GC count:", gc_count)
output_file = folder / "DNA_analysis_results.txt"

with open(output_file, "w") as f:
    f.write("DNA SEQUENCE ANALYSIS\n")
    f.write("=====================\n")
    f.write(f"Sequence ID: NC_045512.2\n")
    f.write(f"Sequence length: {len(sequence)}\n")
    f.write(f"A count: {A_count}\n")
    f.write(f"T count: {T_count}\n")
    f.write(f"G count: {G_count}\n")
    f.write(f"C count: {C_count}\n")
    f.write(f"GC content: {gc_count / len(sequence) * 100:.2f}%\n")
    f.write(f"AT content: {at_content:.2f}%\n")

print("Results saved successfully!")

complement = ""

for base in sequence:
    if base == "A":
        complement += "T"
    elif base == "T":
        complement += "A"
    elif base == "G":
        complement += "C"
    elif base == "C":
        complement += "G"

reverse_complement = complement[::-1]

print("Reverse Complement:")
print(reverse_complement[:100])

valid_bases = set("ATGC")

if set(sequence.upper()).issubset(valid_bases):
    print("DNA sequence is valid")
else:
    print("DNA sequence contains invalid bases")

print("\n--- NUCLEOTIDE FREQUENCY ---")

for base in "ATGC":
    count = sequence.count(base)
    percentage = (count / len(sequence)) * 100

    print(base, "Count:", count)
    print(base, "Percentage:", round(percentage, 2), "%")

window_size = 1000
step_size = 500

print("\n--- SLIDING WINDOW GC ANALYSIS ---")

for i in range(0, len(sequence) - window_size + 1, step_size):

    window = sequence[i:i + window_size]

    gc = window.count("G") + window.count("C")

    gc_percentage = (gc / len(window)) * 100

    print("Position:", i + 1, "-", i + window_size)
    print("GC Content:", round(gc_percentage, 2), "%")
import matplotlib.pyplot as plt
positions = []
gc_values = []

window_size = 1000
step_size = 500

for i in range(0, len(sequence) - window_size + 1, step_size):

    window = sequence[i:i + window_size]

    gc = window.count("G") + window.count("C")

    gc_percentage = (gc / window_size) * 100

    positions.append(i + 1)
    gc_values.append(gc_percentage)

# Create graph
plt.figure(figsize=(10, 5))

plt.plot(positions, gc_values)

plt.xlabel("DNA Sequence Position")
plt.ylabel("GC Content (%)")

plt.title("SARS-CoV-2 Genome GC Content")

plt.savefig("GC_content_graph.png")

plt.show()