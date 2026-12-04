import sys
from pathlib import Path


# Input File
if len(sys.argv) != 2:
    print("Usage: python3 eb-edit.py file.ebraw")
    sys.exit(1)

fn_raw = Path(sys.argv[1])

if not fn_raw.is_file():
    print(f"File not found: {fn_raw}")
    sys.exit(1)

if fn_raw.suffix != ".ebraw":
    print("Input file must have the .ebraw extension.")
    sys.exit(1)

fn_eb = fn_raw.with_suffix(".eb")
fn_plt = fn_raw.with_suffix(".plt")
fn_pdf = fn_raw.with_suffix(".pdf")


# Read Energy Band Data
data = {}
point = []
point_label = []

with open(fn_raw, "r", encoding="utf-8") as f:

    # Read Header
    material, method, model = f.readline().split()
    np = int(f.readline())

    for i in range(np):
        label, x = f.readline().split(maxsplit=1)
        point.append(float(x))
        point_label.append(label.strip())

    # Read Energy Bands
    for line in f:
        if not line.strip():
            continue

        k, e = map(float, line.split())
        data.setdefault(k, []).append(e)


# Sort Energy Bands
kpoints = sorted(data)

for k in kpoints:
    data[k].sort(reverse=True)

nb = len(data[kpoints[0]])


# Output Energy Band Data
with open(fn_eb, "w") as f:
    for i in range(nb):
        for k in kpoints:
            f.write(f"{k:20.12f} {data[k][i]:20.12f}\n")
        f.write("\n\n")


# Gnuplot Settings
xmin = point[0]
xmax = point[-1]

xtics = ", ".join(
    f'"{point_label[i]}" {point[i]:.12g}'
    for i in range(np)
)


# Generate Gnuplot Script
with open(fn_plt, "w", encoding="utf-8") as f:
    f.write(f"""reset
unset key
set encoding utf8

# Input and Output
filename = "{fn_eb}"

output = 1    # 1: Display
              # 2: PDF

if (output == 1) {{
    set terminal qt enhanced font "Times New Roman,16" size 750,600
}}

if (output == 2) {{
    set terminal pdfcairo enhanced font "Times New Roman,16" size 5,4
    set output "{fn_pdf}"
}}

# Range
set xrange [{xmin:.12g}:{xmax:.12g}]
set yrange [*:*]

# Labels
set ylabel "Energy (eV)"

# Tics
set xtics ({xtics})
set ytics auto

# Plot
plot filename using 1:2 with lines lw 2 lc rgb "blue"

if (output == 1) {{
    pause -1
    set terminal qt close
}}

if (output == 2) {{
    unset output
}}
""")


print(f"Generated: {fn_eb}")
print(f"Generated: {fn_plt}")