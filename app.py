import gradio as gr
import subprocess
import pysam
import pandas as pd
import os
from collections import Counter

# --- Core Bioinformatics Functions ---

def run_alignment(fasta_path, fastq_path, output_sam_path):
    """
    Aligns FASTQ reads to a FASTA reference using minimap2.
    """
    try:
        # minimap2 command for nanopore amplicon sequencing
        command = [
            "minimap2",
            "-a",          # Output in SAM format
            "-x", "map-ont", # Preset for Oxford Nanopore reads
            fasta_path,
            fastq_path
        ]
        with open(output_sam_path, "w") as sam_file:
            process = subprocess.run(command, stdout=sam_file, stderr=subprocess.PIPE, text=True, check=True)
        return output_sam_path, None
    except subprocess.CalledProcessError as e:
        return None, f"Minimap2 Error: {e.stderr}"
    except FileNotFoundError:
        return None, "Minimap2 not found. Make sure it is installed and in the system's PATH."


def quantify_variants(sam_path, fasta_path, region_str=None):
    """
    Quantifies variants from a SAM file against a reference FASTA.
    """
    try:
        # Sort and index the SAM file to create a BAM file
        bam_path = sam_path.replace(".sam", ".bam")
        pysam.sort("-o", bam_path, sam_path)
        pysam.index(bam_path)

        # Load the reference and alignment files
        reference = pysam.FastaFile(fasta_path)
        samfile = pysam.AlignmentFile(bam_path, "rb")

        ref_name = reference.references[0]
        ref_seq = reference.fetch(ref_name)
        ref_len = len(ref_seq)
        
        # Parse region or use the whole sequence
        start = 0
        end = ref_len
        if region_str:
            try:
                start, end = map(int, region_str.split('-'))
            except ValueError:
                return None, "Invalid region format. Use 'start-end', e.g., '50-150'."

        results = []
        # Pileup generates a column-by-column summary of the alignment
        for pileupcolumn in samfile.pileup(ref_name, start, end, truncate=True, stepper='all'):
            pos = pileupcolumn.pos
            ref_base = ref_seq[pos]
            
            # Count bases and indels at this position
            bases = pileupcolumn.get_query_sequences(add_indels=True)
            base_counts = Counter(b.upper() for b in bases)
            
            # Find variants by comparing read bases to the reference
            for base, count in base_counts.items():
                if base != ref_base:
                    # Handle insertions and deletions
                    variant_type = "Substitution"
                    if '*' in base:
                        variant_type = "Deletion"
                        base = "DEL"
                    elif '+' in base:
                        variant_type = "Insertion"
                        # Format for readability, e.g., "+T", "+AG"
                        base = base.replace(base[0], f"+{base.split(base[0])[1]}")

                    results.append({
                        "Position": pos + 1, # 1-based coordinate
                        "Reference Base": ref_base,
                        "Variant": base,
                        "Count": count,
                        "Type": variant_type
                    })

        samfile.close()
        reference.close()

        if not results:
            return pd.DataFrame(columns=["Position", "Reference Base", "Variant", "Count", "Type"]), "No variants found in the specified region."

        return pd.DataFrame(results), "Analysis complete."

    except Exception as e:
        return None, f"Variant Quantification Error: {str(e)}"

# --- Main Analysis Function for Gradio ---

def analyze_sequencing(fasta_file, fastq_file, region):
    """
    The main function that orchestrates the analysis pipeline for Gradio.
    """
    if fasta_file is None or fastq_file is None:
        return None, "Please upload both a reference FASTA and a FASTQ file."

    # Define file paths
    fasta_path = fasta_file.name
    fastq_path = fastq_file.name
    sam_path = "output.sam"

    # Step 1: Run Alignment
    aligned_sam, error = run_alignment(fasta_path, fastq_path, sam_path)
    if error:
        return None, error

    # Step 2: Quantify Variants
    variants_df, message = quantify_variants(aligned_sam, fasta_path, region)
    
    # Clean up intermediate files
    for f in [sam_path, sam_path.replace(".sam", ".bam"), sam_path.replace(".sam", ".bam.bai")]:
        if os.path.exists(f):
            os.remove(f)

    return variants_df, message

# --- Gradio Interface Definition ---

with gr.Blocks() as demo:
    gr.Markdown("# Nanoscope: Nanopore Amplicon Variant Quantification")
    gr.Markdown("Upload your reference sequence (FASTA) and Nanopore reads (FASTQ) to identify and quantify variants.")

    with gr.Row():
        with gr.Column():
            ref_fasta = gr.File(label="Reference Sequence (FASTA)")
            read_fastq = gr.File(label="Nanopore Reads (FASTQ)")
            region_input = gr.Textbox(label="Region to Analyze (optional)", placeholder="e.g., 50-200. Leave blank for whole sequence.")
            analyze_btn = gr.Button("Analyze", variant="primary")
        with gr.Column():
            status_output = gr.Textbox(label="Status", interactive=False)
            results_output = gr.DataFrame(label="Variant Quantification Results")

    analyze_btn.click(
        fn=analyze_sequencing,
        inputs=[ref_fasta, read_fastq, region_input],
        outputs=[results_output, status_output]
    )
    
    gr.Markdown("## How it works\n1. Reads are aligned to your reference using `minimap2`.\n2. The alignment is processed using `pysam` to create a 'pileup' of bases at each position.\n3. Any base that does not match the reference is counted as a variant and displayed in the table.")

demo.launch()