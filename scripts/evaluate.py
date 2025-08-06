#!/usr/bin/env python3
# This script is designed for evaluating genome assemblies.
# Outputs for each reference genome will be placed in a subdirectory named after the reference.
#
# How it works:
# 1. Argument parsing: Reads reference, reconstructed genomes, output dir, tool paths, execution mode, and timeout.
# 2. A subdirectory is created within the main output directory, named after the reference genome.
#    All subsequent outputs (reports, intermediate files in full_mode, visualizations) are placed within this subdirectory.
# 3. Execution Modes (--mode):
#    - 'all' (default): Runs QUAST, FastANI, and visualization (if --visualize is set).
#    - 'quast': Runs only QUAST.
#    - 'fastani': Runs only FastANI and visualization (if --visualize is set).
# 4. Timeout (--timeout): Optional timeout in seconds for each external tool call (QUAST, FastANI, visualize.py)
#    per genome. If a tool exceeds this, it's terminated for that genome, and processing continues.
# 5. For each reconstructed genome (based on selected mode and timeout):
#    a. QUAST analysis (if mode 'all' or 'quast').
#    b. FastANI analysis (if mode 'all' or 'fastani').
#    c. pyGenomeViz visualization (if FastANI ran, --visualize is set, and mode is 'all' or 'fastani').
#       Visualization images are saved in the reference-specific output dir or, if --full_mode,
#       in the assembly's specific subdirectory within the reference-specific dir.
# 6. Aggregation & Reporting: Results are collected, merged with previous reports (if any),
#    and a summary table is generated, highlighting best metrics. Metrics for skipped or timed-out tools
#    will appear as 'N/A'.
#
# --full_mode (boolean flag): If set, saves all intermediate QUAST/FastANI files (including HTML reports from QUAST)
# and visualizations from selected analyses in structured subdirectories. Otherwise, temporary directories are used and cleaned up.


import argparse
import subprocess
import os
import pandas as pd
import shutil
from pathlib import Path
import logging
import numpy as np
import tempfile
import re
import sys

# Setup basic logging to provide progress and error information.
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s', stream=sys.stdout)

# Defines the metrics to be extracted from tool outputs.
# 'parse_name' and 'misa_parse_name' are the keys to look for in QUAST reports.
# 'better' defines the optimization goal: 'high', 'low', 'closer_to_1', or 'closer_to_ref'.
# 'type' is for correct parsing and formatting.
METRICS_DEFINITION = {
    'Assembly length': {'parse_name': 'Total length (>= 0 bp)', 'better': 'closer_to_ref', 'type': int},
    'Total aligned length': {'parse_name': 'Total aligned length', 'better': 'high', 'type': int},
    'Largest alignment': {'parse_name': 'Largest alignment', 'better': 'high', 'type': int},
    'Genome fraction (%)': {'parse_name': 'Genome fraction (%)', 'better': 'high', 'type': float},
    'GC (%)': {'parse_name': 'GC (%)', 'better': 'info', 'type': float},
    'NA50': {'parse_name': 'NA50', 'better': 'high', 'type': int},
    'LA50': {'parse_name': 'LA50', 'better': 'low', 'type': int},
    '# N\'s per 100 kbp': {'parse_name': "# N's per 100 kbp", 'better': 'low', 'type': float},
    'Duplication ratio': {'parse_name': 'Duplication ratio', 'better': 'closer_to_1', 'type': float},
    '# misassemblies': {'parse_name': '# misassemblies', 'misa_parse_name': '# misassemblies', 'better': 'low', 'type': int},
    '# relocations': {'misa_parse_name': '    # c. relocations', 'better': 'low', 'type': int},
    '# inversions': {'misa_parse_name': '    # c. inversions', 'better': 'low', 'type': int},
    '# mismatches': {'misa_parse_name': '# mismatches', 'better': 'low', 'type': int},
    '# indels': {'misa_parse_name': '# indels', 'better': 'low', 'type': int},
    '# local misassemblies': {'parse_name': '# local misassemblies', 'misa_parse_name': '# local misassemblies', 'better': 'low', 'type': int},
    'Length Ratio (Recon/Ref)': {'parse_name': 'CALCULATED', 'better': 'closer_to_1', 'type': float},
    'ANI (%)': {'parse_name': 'FASTANI_ANI', 'better': 'high', 'type': float},
    '_Reference length_internal': {'parse_name': 'Reference length', 'better': 'info', 'type': int}, # Internal use
    '# Contigs': {'parse_name': '# contigs (>= 0 bp)', 'better': 'low', 'type': int},
    'NG50': {'parse_name': 'NG50', 'better': 'high', 'type': int},
    'Largest contig': {'parse_name': 'Largest contig', 'better': 'high', 'type': int},
    '# Mismatches per 100 kbp': {'misa_parse_name': '# mismatches per 100 kbp', 'better': 'low', 'type': float},
    '# Indels per 100 kbp': {'misa_parse_name': '# indels per 100 kbp', 'better': 'low', 'type': float},
}

# Sets the desired column order for the final summary report.
COLUMN_ORDER = [
    '# Contigs',
    'NG50',
    'NA50',
    'Largest contig',
    'Largest alignment',
    'Assembly length',
    'Length Ratio (Recon/Ref)',
    'Genome fraction (%)',
    'Duplication ratio',
    'GC (%)',
    '# misassemblies',
    '# Mismatches per 100 kbp',
    '# Indels per 100 kbp',     
    '# mismatches',
    '# indels',
    '# relocations',
    '# inversions',
    '# local misassemblies',
    '# N\'s per 100 kbp',
    'ANI (%)',
]


def run_command(command, cwd=None, timeout=None):
    """Executes a shell command, capturing its output and handling errors."""
    command_str = ' '.join(map(str, command))
    logging.info(f"Running command: {command_str}" + (f" (Timeout: {timeout}s)" if timeout else ""))
    try:
        process = subprocess.run(
            command, capture_output=True, text=True, check=True, cwd=cwd, timeout=timeout
        )
        return process.stdout, process.stderr
    except subprocess.TimeoutExpired as e:
        logging.error(f"Command timed out after {timeout}s: {command_str}")
        if e.stderr: logging.error(f"Timeout stderr: {e.stderr.strip()}")
        raise
    except subprocess.CalledProcessError as e:
        logging.error(f"Command failed with exit code {e.returncode}: {command_str}")
        if e.stderr: logging.error(f"Stderr: {e.stderr.strip()}")
        raise
    except FileNotFoundError:
        logging.error(f"Command not found: {command[0]}. Please ensure it is installed and in your PATH.")
        raise

def parse_quast_report(report_path: Path):
    """Parses a QUAST 'report.tsv' file into a dictionary."""
    if not report_path.exists():
        logging.warning(f"QUAST report not found: {report_path}")
        return {}
    metrics = {}
    with report_path.open('r') as f:
        for line in f:
            if '\t' not in line: continue
            key, value_str = line.strip().split('\t', 1)
            key, value_str = key.strip(), value_str.strip()
            if value_str.lower() in ['-', 'n/a']:
                metrics[key] = np.nan
            else:
                try:
                    metrics[key] = float(value_str) if '.' in value_str else int(value_str)
                except ValueError:
                    metrics[key] = value_str
    return metrics

def parse_misassemblies_report(report_path: Path):
    """Parses the QUAST 'misassemblies_report.tsv' for detailed error counts."""
    if not report_path.exists():
        logging.warning(f"QUAST misassemblies report not found: {report_path}")
        return {}

    key_patterns = {
        name: details['misa_parse_name'].strip()
        for name, details in METRICS_DEFINITION.items() if 'misa_parse_name' in details
    }
    metrics = {}
    with report_path.open('r') as f:
        for line in f:
            line_stripped = line.strip()
            for display_name, file_key in key_patterns.items():
                if line_stripped.startswith(file_key):
                    value_part = line_stripped[len(file_key):].strip()
                    value_match = re.search(r"(\d+(\.\d+)?)", value_part)
                    if value_match:
                        value_str = value_match.group(1)
                        try:
                            metrics[display_name] = float(value_str) if '.' in value_str else int(value_str)
                        except ValueError:
                            pass
                    else:
                        metrics[display_name] = np.nan
                    break
    return metrics

def parse_fastani_output(output_path: Path):
    """Parses a FastANI output file to get the ANI score."""
    if not output_path.exists():
        logging.warning(f"FastANI output not found: {output_path}")
        return np.nan
    try:
        with output_path.open('r') as f:
            parts = f.readline().strip().split('\t')
            return float(parts[2]) if len(parts) >= 3 else np.nan
    except (ValueError, IndexError):
        logging.warning(f"Could not parse ANI score from: {output_path}")
        return np.nan

def get_base_name(file_path: Path):
    """Generates a clean base name from a FASTA file path."""
    name = file_path.name
    for _ in range(3):
        for suffix in ['.fasta', '.fa', '.fna', '.gz', '.assembly', '.contigs', '.scaffolds', '.genome', '_genomic']:
            if name.lower().endswith(suffix):
                name = name[:-len(suffix)]
    return name

def extract_k_value(name_str):
    """Extracts the k-mer size from an assembly name string for sorting."""
    match = re.search(r'[_-]k(\d+)', name_str, re.IGNORECASE)
    if not match: match = re.search(r'k(\d+)', name_str, re.IGNORECASE)
    return int(match.group(1)) if match else float('inf')

def _generate_and_save_summary(df, report_path, ref_length):
    """Styles the final DataFrame, highlights best metrics, and saves it."""
    if df.empty:
        logging.warning("No data available to generate a summary report.")
        return

    df_clean = df.copy()

    if 'Name' not in df_clean.columns:
        df_clean = df_clean.reset_index().rename(columns={'index': 'Name'})

    for col in COLUMN_ORDER:
        if col in df_clean.columns:
            s = pd.to_numeric(
                df_clean[col].astype(str).str.replace(r'[^\d.-]', '', regex=True),
                errors='coerce'
            )
            df_clean[col] = s

    df_clean['k_value'] = df_clean['Name'].map(lambda name: extract_k_value(str(name)))
    df_clean.sort_values(by=['k_value', 'Name'], inplace=True)
    df_clean.drop(columns=['k_value'], inplace=True)
    df_clean.set_index('Name', inplace=True)

    def smart_format(x):
        """Formats a number as an integer if it's a whole number, else as a float."""
        if pd.isna(x):
            return "N/A"
        if np.isclose(x, round(x)):
            return f"{int(round(x)):,}"
        return f"{x:.3f}"

    styled_df = pd.DataFrame(index=df_clean.index)
    displayable_metrics = {k: v for k, v in METRICS_DEFINITION.items() if not k.startswith('_')}

    for col, props in displayable_metrics.items():
        if col not in df_clean.columns: continue
        series = df_clean[col]
        
        if props['type'] in [int, float]:
            styled_df[col] = series.apply(smart_format)
        else:
            styled_df[col] = series.fillna("N/A").astype(str)
    
    for metric, props in displayable_metrics.items():
        if metric not in df_clean.columns or props.get('better') == 'info': continue
        col_data = df_clean[metric].dropna()
        if col_data.empty: continue

        best_val = None
        try:
            direction = props['better']
            if direction == 'high': best_val = col_data.max()
            elif direction == 'low': best_val = col_data.min()
            elif direction == 'closer_to_1': best_val = col_data.loc[(col_data - 1).abs().idxmin()]
            elif direction == 'closer_to_ref' and ref_length: best_val = col_data.loc[(col_data - ref_length).abs().idxmin()]
        except (IndexError, ValueError):
            continue

        if best_val is not None:
            best_indices = df_clean.index[np.isclose(df_clean[metric], best_val)]
            styled_df.loc[best_indices, metric] = styled_df.loc[best_indices, metric].astype(str) + "*"



    final_cols = [col for col in COLUMN_ORDER if col in styled_df.columns]
    styled_df = styled_df[final_cols]

    styled_df.to_csv(report_path, sep='\t')
    logging.info(f"Evaluation report saved to: {report_path}")

    print("\n--- Evaluation Summary ---")
    try:
        from tabulate import tabulate
        df_for_print = styled_df.reset_index().rename(columns={'index': 'Name'})
        print(tabulate(df_for_print, headers='keys', tablefmt='pipe', stralign="right"))
    except ImportError:
        logging.warning("Module 'tabulate' not found. Printing simple TSV instead.")
        print(styled_df.to_csv(sep='\t'))

def main():
    parser = argparse.ArgumentParser(
        description="Evaluate genome assemblies using QUAST and FastANI.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument("-r", "--reference", type=Path, required=True, help="Path to the reference genome FASTA file.")
    parser.add_argument("-q", "--reconstructed", type=Path, nargs='+', required=True, help="Paths to one or more reconstructed genome FASTA files.")
    parser.add_argument("-o", "--output_dir", type=Path, required=True, help="Main directory to store all outputs.")
    parser.add_argument("--quast_path", type=str, default="quast.py", help="Path or command for quast.py.")
    parser.add_argument("--fastani_path", type=str, default="fastANI", help="Path or command for fastANI.")
    parser.add_argument("--mode", choices=['all', 'quast', 'fastani'], default='all', help="Execution mode.")
    parser.add_argument("--timeout", type=int, default=None, help="Timeout in seconds for each external tool call.")
    parser.add_argument("--visualize", action="store_true", help="Generate a pyGenomeViz plot from FastANI output.")
    parser.add_argument("--visualize_script_path", type=Path, help="Path to the visualize.py script (default: script's directory).")
    parser.add_argument("--visualize_cmap", type=str, default="viridis", help="Colormap for visualization.")
    parser.add_argument("--full_mode", action="store_true", help="Keep all intermediate files (including QUAST HTML reports) in named subdirectories.")
    parser.add_argument("--threads", type=int, default=8, help="Number of threads for QUAST/FastANI.")
    args = parser.parse_args()

    try:
        args.reference = args.reference.resolve(strict=True)
        args.reconstructed = [p.resolve(strict=True) for p in args.reconstructed]
    except FileNotFoundError as e:
        logging.error(f"Input file not found: {e.filename}")
        return

    ref_base_name = get_base_name(args.reference)
    ref_specific_output_dir = args.output_dir / ref_base_name
    ref_specific_output_dir.mkdir(parents=True, exist_ok=True)
    logging.info(f"All outputs will be placed in: {ref_specific_output_dir}")

    all_results = []
    ref_length = None

    sorted_recons = sorted(args.reconstructed, key=lambda p: (extract_k_value(get_base_name(p)), get_base_name(p)))

    for recon_fasta in sorted_recons:
        recon_name = get_base_name(recon_fasta)
        logging.info(f"Processing assembly: {recon_name}")

        current_metrics = {"Name": recon_name}
        timed_out = False
        
        if args.full_mode:
            recon_output_dir = ref_specific_output_dir / recon_name
            recon_output_dir.mkdir(exist_ok=True)
            work_dir_manager = recon_output_dir
        else:
            work_dir_manager = tempfile.TemporaryDirectory(prefix=f"{recon_name}_", dir=ref_specific_output_dir)

        with work_dir_manager as work_dir_path:
            work_dir = Path(work_dir_path)

            if args.mode in ['all', 'quast']:
                quast_dir = work_dir / 'quast_results'
                main_report = quast_dir / "report.tsv"
                misa_report = quast_dir / "contigs_reports" / "misassemblies_report.tsv"

                if args.full_mode and main_report.exists() and misa_report.exists():
                    logging.info(f"Found existing QUAST results for {recon_name}, skipping run.")
                else:
                    logging.info("--- Running QUAST ---")
                    quast_cmd = [
                        args.quast_path, "-o", str(quast_dir), "-r", str(args.reference), str(recon_fasta),
                        "--threads", str(args.threads)
                    ]
                    if not args.full_mode:
                        quast_cmd.extend(["--no-html", "--no-icarus"])

                    try:
                        run_command(quast_cmd, timeout=args.timeout)
                    except (subprocess.TimeoutExpired, subprocess.CalledProcessError, FileNotFoundError):
                        logging.error(f"QUAST failed for {recon_name}. Some metrics will be missing.")
                        timed_out = True

                if not timed_out:
                    main_metrics = parse_quast_report(main_report)
                    misa_metrics = parse_misassemblies_report(misa_report)
                    for name, details in METRICS_DEFINITION.items():
                        p_name = details.get('parse_name')
                        m_name = details.get('misa_parse_name')

                        if m_name and m_name in misa_metrics:
                            current_metrics[name] = misa_metrics[m_name]
                        elif p_name and p_name in main_metrics:
                             current_metrics[name] = main_metrics[p_name]


                    if not ref_length and '_Reference length_internal' in current_metrics and pd.notna(current_metrics['_Reference length_internal']):
                        ref_length = int(current_metrics['_Reference length_internal'])
                        logging.info(f"Reference length set to {ref_length:,} bp (from QUAST).")

            if not timed_out and args.mode in ['all', 'fastani']:
                fastani_output = work_dir / f"{recon_name}_fastani.txt"
                fastani_visual = work_dir / f"{recon_name}_fastani.txt.visual"

                if args.full_mode and fastani_output.exists():
                     logging.info(f"Found existing FastANI results for {recon_name}, skipping run.")
                else:
                    logging.info("--- Running FastANI ---")
                    fastani_cmd = [
                        args.fastani_path, "-r", str(args.reference), "-q", str(recon_fasta),
                        "-o", str(fastani_output), "--threads", str(args.threads)
                    ]
                    if args.visualize: fastani_cmd.append("--visualize")
                    try:
                        run_command(fastani_cmd, timeout=args.timeout)
                    except (subprocess.TimeoutExpired, subprocess.CalledProcessError, FileNotFoundError):
                        logging.error(f"FastANI failed for {recon_name}. ANI will be missing.")
                        timed_out = True

                if not timed_out:
                    current_metrics['ANI (%)'] = parse_fastani_output(fastani_output)

                    if args.visualize and fastani_visual.exists():
                        logging.info("--- Running Visualization ---")
                        viz_script = args.visualize_script_path or (Path(sys.argv[0]).parent / "visualize.py")
                        viz_image = (recon_output_dir if args.full_mode else ref_specific_output_dir) / f"{recon_name}.png"
                        viz_cmd = [
                            sys.executable, str(viz_script), str(recon_fasta), str(args.reference),
                            str(fastani_visual), str(viz_image), "--cmap", args.visualize_cmap, "--curve"
                        ]
                        try:
                            run_command(viz_cmd, timeout=args.timeout)
                        except (subprocess.TimeoutExpired, subprocess.CalledProcessError, FileNotFoundError):
                             logging.error(f"Visualization failed for {recon_name}.")
                    elif args.visualize:
                        logging.warning(f"Could not find FastANI visual file for {recon_name}, skipping visualization.")

        if ref_length and 'Assembly length' in current_metrics and pd.notna(current_metrics['Assembly length']):
            current_metrics['Length Ratio (Recon/Ref)'] = current_metrics['Assembly length'] / ref_length
        all_results.append(current_metrics)

    if not all_results:
        logging.info("Evaluation complete. No new results were generated.")
        return

    current_df = pd.DataFrame(all_results).set_index("Name")
    report_path = ref_specific_output_dir / f"{ref_base_name}_evaluation_report.tsv"

    if report_path.exists():
        logging.info(f"Merging new results into existing report: {report_path}")
        try:
            existing_df = pd.read_csv(report_path, sep='\t', index_col=0)
            existing_df.index = existing_df.index.str.strip().str.replace(r'\s*\**$', '', regex=True)
            final_df = pd.concat([existing_df[~existing_df.index.isin(current_df.index)], current_df])
        except Exception as e:
            logging.error(f"Could not merge with existing report due to error: {e}. Overwriting.")
            final_df = current_df
    else:
        final_df = current_df
        
    final_df = final_df.drop(columns=['_Reference length_internal'], errors='ignore')

    _generate_and_save_summary(final_df, report_path, ref_length)
    logging.info("Evaluation script finished.")

if __name__ == "__main__":
    main()