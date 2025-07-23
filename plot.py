import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from scipy.stats import ttest_1samp

def create_genome_comparison_plot(filepath='stats.tsv'):
    """
    Reads genome assembly statistics and creates a bar plot comparing
    a population mean against a reference genome for each chromosome.

    Args:
        filepath (str): The path to the tab-separated values file (e.g., 'stats.tsv').
    """
    try:
        # Load the dataset from the provided TSV file
        df = pd.read_csv(filepath, sep='\t')
    except FileNotFoundError:
        print(f"Error: The file '{filepath}' was not found.")
        print("Please make sure the 'stats.tsv' file is in the same directory as the script.")
        return

    # --- 1. Data Preparation ---

    # Define the population samples and the reference sample
    populations = ['ESP099', 'F11018', 'F11023', 'F20048', 'F20089', 'F34065', 'F66014', 'F66027']
    reference_col = 'A17'

    # Ensure all specified population/reference columns exist in the dataframe
    for col in populations + [reference_col]:
        if col not in df.columns:
            print(f"Error: Column '{col}' not found in the file.")
            return

    # Filter out contigs belonging to 'Chr0' as requested
    df_filtered = df[~df['Contig'].str.contains('Chr0', na=False)].copy()

    # --- 2. Chromosome and 'Unknown' Categorization ---

    # Categorize each contig as a main chromosome (1-8) or 'Unknown'
    # This function extracts the chromosome number or assigns 'Unknown'
    def get_chromosome_category(contig_name):
        # Check for standard chromosome format, e.g., 'MtrunA17Chr1'
        if 'Chr' in contig_name:
            # Extract the numeric part after 'Chr'. Handles 'Chr1' and 'Chr1c...'
            # It splits by 'Chr', takes the second part (e.g., '1' or '1c...'),
            # and then splits by 'c' to isolate the chromosome number.
            chrom_part = contig_name.split('Chr')[1]
            chrom_num = chrom_part.split('c')[0]
            if chrom_num.isdigit() and 1 <= int(chrom_num) <= 8:
                return f'Chr{chrom_num}'
        # All other contigs (e.g., mitochondrial, unplaced scaffolds) are 'Unknown'
        return 'Unknown'

    df_filtered['Category'] = df_filtered['Contig'].apply(get_chromosome_category)

    # Group the data by the new category and sum the contig sizes
    # This aggregates all contigs for 'Chr1', 'Chr2', etc., into single rows
    df_grouped = df_filtered.groupby('Category').sum(numeric_only=True)

    # --- 3. Calculate Statistics ---

    # Get the chromosome labels in sorted order (Chr1, Chr2, ...)
    chrom_labels = sorted([cat for cat in df_grouped.index if cat.startswith('Chr')],
                          key=lambda x: int(x.replace('Chr', '')))

    # Separate chromosome data from 'Unknown' data
    df_chroms = df_grouped.loc[chrom_labels]

    # The 'Unknown' category is the sum of all rows not in the main chromosomes
    df_unknown = df_grouped[df_grouped.index == 'Unknown']

    # Calculate mean and standard deviation for the population across each chromosome
    pop_means_chrom = df_chroms[populations].mean(axis=1)
    pop_std_chrom = df_chroms[populations].std(axis=1)
    ref_values_chrom = df_chroms[reference_col]

    # Calculate stats for the single 'Unknown' category
    pop_mean_unknown = df_unknown[populations].sum().mean()
    pop_std_unknown = df_unknown[populations].sum().std()

    # Combine the results for plotting
    plot_labels = chrom_labels + ['Unknown']
    pop_means = list(pop_means_chrom) + [pop_mean_unknown]
    pop_stds = list(pop_std_chrom) + [pop_std_unknown]
    # Add a placeholder for the 'Unknown' reference bar, which will not be plotted
    ref_values = list(ref_values_chrom) + [0]

    # Convert values from bases to Megabases (Mb) for better readability on the plot
    pop_means_mb = np.array(pop_means) / 1e6
    pop_stds_mb = np.array(pop_stds) / 1e6
    ref_values_mb = np.array(ref_values) / 1e6

    # --- 4. Plotting ---

    # Set up the plot style and figure size
    plt.style.use('seaborn-v0_8-whitegrid')
    fig, ax = plt.subplots(figsize=(16, 9))

    # Set positions for the bars on the x-axis
    x = np.arange(len(plot_labels))
    width = 0.35  # Width of each bar

    # Plot the population mean bars for the main chromosomes (offset to the left)
    rects1_chrom = ax.bar(x[:-1] - width/2, pop_means_mb[:-1], width,
                          label='Population Mean', color='#4682B4',
                          yerr=pop_stds_mb[:-1], capsize=5, ecolor='black')

    # Plot the population mean bar for 'Unknown' (centered, with no offset)
    rects1_unknown = ax.bar(x[-1], pop_means_mb[-1], width,
                            color='#4682B4', # Same color, no label to avoid duplicates in legend
                            yerr=pop_stds_mb[-1], capsize=5, ecolor='black')

    # Plot the reference bars for the main chromosomes (offset to the right)
    rects2 = ax.bar(x[:-1] + width/2, ref_values_mb[:-1], width,
                    label=f'Reference ({reference_col})', color='#FF7F50')

    # --- 5. Final Touches and Customization ---

    # Set labels, title, and ticks
    ax.set_ylabel('Assembled Size (Mb)', fontsize=14, fontweight='bold')
    ax.set_xticks(x)
    ax.set_xticklabels(plot_labels, fontsize=12)
    ax.legend(fontsize=12)

    # Format the y-axis to include commas for thousands
    ax.yaxis.set_major_formatter(mticker.StrMethodFormatter('{x:,.0f}'))
    ax.grid(axis='x') # Remove vertical grid lines for a cleaner look

    # Add data labels on top of the bars for clarity
    ax.bar_label(rects1_chrom, padding=3, fmt='%.1f', fontsize=9)
    ax.bar_label(rects1_unknown, padding=3, fmt='%.1f', fontsize=9)
    ax.bar_label(rects2, padding=3, fmt='%.1f', fontsize=9)

    # Remove top and right spines for a cleaner look
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    # Adjust layout to prevent labels from overlapping
    fig.tight_layout()

    # Display the plot
    plt.savefig('scaffold_comparison_plot.png', dpi=300)

    # --- 6. Statistical Testing ---

    # Statistical test: For each chromosome, test if population mean is significantly greater than reference
    ttest_results = []
    for chrom in chrom_labels:
        pop_vals = df_chroms.loc[chrom, populations].values
        ref_val = df_chroms.loc[chrom, reference_col]
        t_stat, p_val = ttest_1samp(pop_vals, ref_val, alternative='greater')
        ttest_results.append({
            "chromosome": chrom,
            "t_stat": round(t_stat, 2),
            "p_value": round(p_val, 4),
            "pop_mean": int(pop_vals.mean()),
            "ref_value": int(ref_val)
        })

    # Write results to ttest.tsv
    pd.DataFrame(ttest_results).to_csv("ttest.tsv", sep="\t", index=False)

if __name__ == '__main__':
    # Execute the function to generate the plot.
    # This assumes 'stats.tsv' is in the same directory.
    create_genome_comparison_plot('stats.tsv')
