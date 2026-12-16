import tkinter as tk
from tkinter import filedialog, messagebox, scrolledtext
from tkinter import ttk

def parse_sequence(raw_text, seq_type):
    lines = raw_text.splitlines()
    seq_parts = []
    for line in lines:
        if line.startswith(">"):
            continue
        seq_parts.append(line.strip())
    
    sequence = "".join(seq_parts).upper()
    if seq_type == "RNA" or "U" in sequence:
        sequence = sequence.replace("U", "T")
    return sequence

def upload_fasta():
    file_path = filedialog.askopenfilename(
        title="Open FASTA/Sequence File",
        filetypes=[("FASTA/Text Files", "*.fasta *.fa *.txt"), ("All Files", "*.*")]
    )
    if file_path:
        try:
            with open(file_path, "r") as file:
                content = file.read()
                input_text.delete("1.0", tk.END)
                input_text.insert(tk.END, content)
        except Exception as e:
            messagebox.showerror("Error", f"Could not read file:\n{e}")

def run_translation():
    raw_sequence = input_text.get("1.0", tk.END).strip()
    if not raw_sequence:
        messagebox.showerror("Error", "Please enter a sequence or upload a FASTA file.")
        return

    seq_type = seq_type_var.get()
    sequence = parse_sequence(raw_sequence, seq_type)

    # Codon dictionary (Original Logic Preserved)
    codon_table = {
        "TTT": "F", "TTC": "F",
        "TTA": "L", "TTG": "L",
        "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
        "TAT": "Y", "TAC": "Y",
        "TAA": "STOP", "TAG": "STOP",
        "TGT": "C", "TGC": "C",
        "TGA": "STOP", "TGG": "W",

        "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
        "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
        "CAT": "H", "CAC": "H",
        "CAA": "Q", "CAG": "Q",
        "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",

        "ATT": "I", "ATC": "I", "ATA": "I",
        "ATG": "M",
        "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
        "AAT": "N", "AAC": "N",
        "AAA": "K", "AAG": "K",
        "AGT": "S", "AGC": "S",
        "AGA": "R", "AGG": "R",

        "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
        "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
        "GAT": "D", "GAC": "D",
        "GAA": "E", "GAG": "E",
        "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G"
    }

    tab1_lines = []
    tab2_lines = []

    # Finding the start codon
    start = sequence.find("ATG")

    if start == -1:
        tab1_lines.append("No start codon found for primary translation.")
    else:
        protein = ""
        for i in range(start, len(sequence), 3):
            codon = sequence[i:i+3]
            if len(codon) < 3:
                break
            if codon not in codon_table or codon_table[codon] == "STOP":
                break
            protein = protein + codon_table[codon]

        tab1_lines.append(f"DNA sequence:\n{sequence}\n")
        tab1_lines.append(f"Protein:\n{protein}\n")

    # Find complement
    complement = ""
    for base in sequence:
        if base == "A":
            complement = complement + "T"
        elif base == "T":
            complement = complement + "A"
        elif base == "C":
            complement = complement + "G"
        elif base == "G":
            complement = complement + "C"
        else:
            complement = complement + base

    # Find reverse complement
    reverse_complement = complement[::-1]

    tab1_lines.append("-" * 40)
    tab1_lines.append(f"Original DNA:\n{sequence}\n")
    tab1_lines.append(f"Reverse Complement:\n{reverse_complement}")

    # Check 3 reading frames of original DNA
    tab2_lines.append("=== Reading Frames (Original DNA) ===")
    for frame in range(3):
        protein = ""
        start_found = False
        frame_header = f"\nReading Frame {frame + 1}:"
        
        for i in range(frame, len(sequence), 3):
            codon = sequence[i:i+3]
            if len(codon) < 3:
                break
            if codon == "ATG":
                start_found = True
                protein = "M"
            elif start_found:
                if codon not in codon_table or codon_table[codon] == "STOP":
                    break
                protein = protein + codon_table[codon]

        if start_found:
            tab2_lines.append(f"{frame_header}\nProtein: {protein}")
        else:
            tab2_lines.append(f"{frame_header}\nNo start codon found.")

    # Check 3 reading frames of reverse complement
    tab2_lines.append("\n" + "=" * 40)
    tab2_lines.append("=== Reading Frames (Reverse Complement) ===")
    for frame in range(3):
        protein = ""
        start_found = False
        frame_header = f"\nReverse Reading Frame {frame + 1}:"
        
        for i in range(frame, len(reverse_complement), 3):
            codon = reverse_complement[i:i+3]
            if len(codon) < 3:
                break
            if codon == "ATG":
                start_found = True
                protein = "M"
            elif start_found:
                if codon not in codon_table or codon_table[codon] == "STOP":
                    break
                protein = protein + codon_table[codon]

        if start_found:
            tab2_lines.append(f"{frame_header}\nProtein: {protein}")
        else:
            tab2_lines.append(f"{frame_header}\nNo start codon found.")

    # Populate Outputs
    output_box_1.config(state=tk.NORMAL)
    output_box_1.delete("1.0", tk.END)
    output_box_1.insert(tk.END, "\n".join(tab1_lines))
    output_box_1.config(state=tk.DISABLED)

    output_box_2.config(state=tk.NORMAL)
    output_box_2.delete("1.0", tk.END)
    output_box_2.insert(tk.END, "\n".join(tab2_lines))
    output_box_2.config(state=tk.DISABLED)

def download_results():
    text_1 = output_box_1.get("1.0", tk.END).strip()
    text_2 = output_box_2.get("1.0", tk.END).strip()
    
    if not text_1 and not text_2:
        messagebox.showwarning("Warning", "No translation results to download.")
        return

    file_path = filedialog.asksaveasfilename(
        defaultextension=".txt",
        filetypes=[("Text Files", "*.txt"), ("All Files", "*.*")],
        title="Save Translation Results"
    )
    if file_path:
        try:
            with open(file_path, "w") as file:
                file.write("=== PRIMARY TRANSLATION & COMPLEMENTS ===\n")
                file.write(text_1 + "\n\n")
                file.write("=== 6-FRAME READING ANALYSIS ===\n")
                file.write(text_2)
            messagebox.showinfo("Success", "Results successfully saved!")
        except Exception as e:
            messagebox.showerror("Error", f"Could not save file:\n{e}")

# --- GUI Setup ---
root = tk.Tk()
root.title("DNA & RNA Sequence Translator")
root.geometry("1050x650")
root.config(bg="#f1f5f9")  # Soft blue-grey background

# Header Title
header_label = tk.Label(root, text="DNA & RNA Sequence Translator", font=("Segoe UI", 18, "bold"), bg="#f1f5f9", fg="#1e293b")
header_label.pack(pady=15)

# Main Container Split (Left = Input, Right = Output)
main_container = tk.Frame(root, bg="#f1f5f9")
main_container.pack(padx=20, pady=(0, 20), fill=tk.BOTH, expand=True)

# LEFT PANEL (Inputs & Controls)
left_panel = tk.Frame(main_container, bg="#ffffff", bd=1, relief=tk.SOLID)
left_panel.pack(side=tk.LEFT, fill=tk.BOTH, expand=False, ipadx=10, ipady=10, padx=(0, 10))
left_panel.config(width=380)

left_title = tk.Label(left_panel, text="Input Sequence", font=("Segoe UI", 12, "bold"), bg="#ffffff", fg="#0284c7")
left_title.pack(anchor="w", padx=10, pady=(10, 10))

# Option Buttons for DNA / RNA
options_frame = tk.Frame(left_panel, bg="#ffffff")
options_frame.pack(anchor="w", padx=10, pady=(0, 10))

type_label = tk.Label(options_frame, text="Type:", font=("Segoe UI", 10, "bold"), bg="#ffffff", fg="#475569")
type_label.pack(side=tk.LEFT, padx=(0, 10))

seq_type_var = tk.StringVar(value="DNA")
dna_radio = tk.Radiobutton(options_frame, text="DNA", variable=seq_type_var, value="DNA", bg="#ffffff", fg="#1e293b", selectcolor="#f1f5f9", font=("Segoe UI", 9, "bold"))
dna_radio.pack(side=tk.LEFT, padx=5)

rna_radio = tk.Radiobutton(options_frame, text="RNA", variable=seq_type_var, value="RNA", bg="#ffffff", fg="#1e293b", selectcolor="#f1f5f9", font=("Segoe UI", 9, "bold"))
rna_radio.pack(side=tk.LEFT, padx=5)

# FASTA Upload Button
upload_btn = tk.Button(left_panel, text="📁 Upload FASTA File", command=upload_fasta, font=("Segoe UI", 9, "bold"), bg="#e2e8f0", fg="#334155", activebackground="#cbd5e1", relief=tk.FLAT, padx=10, pady=5)
upload_btn.pack(anchor="w", padx=10, pady=(0, 10))

# Sequence Input Text Box
input_label = tk.Label(left_panel, text="Sequence Data:", font=("Segoe UI", 9, "bold"), bg="#ffffff", fg="#475569")
input_label.pack(anchor="w", padx=10, pady=(0, 5))

input_text = tk.Text(left_panel, height=12, width=38, font=("Courier New", 9), bg="#f8fafc", fg="#0f172a", relief=tk.SOLID, bd=1)
input_text.pack(padx=10, pady=(0, 15), fill=tk.BOTH, expand=True)

# Action Buttons
btn_frame = tk.Frame(left_panel, bg="#ffffff")
btn_frame.pack(padx=10, pady=(0, 10), fill=tk.X)

translate_btn = tk.Button(btn_frame, text="Run Translation", command=run_translation, font=("Segoe UI", 10, "bold"), bg="#0284c7", fg="white", activebackground="#0369a1", activeforeground="white", relief=tk.FLAT, pady=8)
translate_btn.pack(fill=tk.X, pady=(0, 8))

download_btn = tk.Button(btn_frame, text="Download Results", command=download_results, font=("Segoe UI", 10, "bold"), bg="#64748b", fg="white", activebackground="#475569", activeforeground="white", relief=tk.FLAT, pady=8)
download_btn.pack(fill=tk.X)


# RIGHT PANEL (Outputs & Tabs)
right_panel = tk.Frame(main_container, bg="#ffffff", bd=1, relief=tk.SOLID)
right_panel.pack(side=tk.RIGHT, fill=tk.BOTH, expand=True)

right_title = tk.Label(right_panel, text="Translation Output", font=("Segoe UI", 12, "bold"), bg="#ffffff", fg="#0284c7")
right_title.pack(anchor="w", padx=15, pady=(10, 5))

# Notebook (Tabs) for Output separation
notebook = ttk.Notebook(right_panel)
notebook.pack(padx=15, pady=(0, 15), fill=tk.BOTH, expand=True)

# Tab 1: Primary Translation & Complements
tab_1 = ttk.Frame(notebook)
notebook.add(tab_1, text="Primary & Complements")
output_box_1 = scrolledtext.ScrolledText(tab_1, wrap=tk.WORD, font=("Courier New", 9), bg="#f8fafc", fg="#0f172a", relief=tk.FLAT, bd=0)
output_box_1.pack(fill=tk.BOTH, expand=True)

# Tab 2: 6 Reading Frames Analysis
tab_2 = ttk.Frame(notebook)
notebook.add(tab_2, text="6-Frame Reading Analysis")
output_box_2 = scrolledtext.ScrolledText(tab_2, wrap=tk.WORD, font=("Courier New", 9), bg="#f8fafc", fg="#0f172a", relief=tk.FLAT, bd=0)
output_box_2.pack(fill=tk.BOTH, expand=True)

root.mainloop()