#!/usr/bin/env python3
"""
Enhanced Aggregate Kallisto vs GSNAP comparison across all samples.
Generates multiple plots, detailed statistics, and comprehensive analysis.
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from sklearn.linear_model import LinearRegression
from scipy import stats
import argparse
import sys

def calculate_standard_error(series):
    """Calculate standard error of the mean."""
    n = len(series)
    if n <= 1:
        return 0
    return stats.sem(series, nan_policy='omit')

def calculate_cv(series):
    """Calculate coefficient of variation (CV%)."""
    mean = series.mean()
    if mean == 0:
        return 0
    return (series.std() / mean) * 100

def main():
    # Parse arguments
    parser = argparse.ArgumentParser(
        description="Aggregate Kallisto vs GSNAP comparison across all samples."
    )
    parser.add_argument(
        "--combined_results", 
        required=True, 
        nargs='+', 
        help="List of *_combined_gene_results.tsv files"
    )
    parser.add_argument(
        "--output_plot", 
        required=True, 
        help="Main scatterplot output (e.g., aggregate_scatterplot.png)"
    )
    parser.add_argument(
        "--output_stats", 
        required=True, 
        help="Summary statistics output (e.g., aggregate_summary_stats.txt)"
    )
    parser.add_argument(
        "--output_errorbar_zoom",
        required=True,
        help="Zoomed error bar plot output"
    )
    parser.add_argument(
        "--output_bland_altman",
        required=True,
        help="Bland-Altman plot output"
    )
    parser.add_argument(
        "--output_top_variable",
        required=True,
        help="Top variable genes plot output"
    )
    parser.add_argument(
        "--output_distributions",
        required=True,
        help="Distribution plots output"
    )
    parser.add_argument(
        "--output_gene_stats",
        required=True,
        help="Gene-level statistics TSV output"
    )
    
    args = parser.parse_args()
    
    print(f"[INFO] Processing {len(args.combined_results)} sample file(s)...")
    
    # Load all combined results files
    all_data = []
    for filepath in args.combined_results:
        try:
            df = pd.read_csv(filepath, sep="\t")
            sample_id = filepath.split("/")[-1].replace("_combined_gene_results.tsv", "")
            
            required_cols = ['gene_name', 'est_counts', 'gsnap_counts']
            if not all(col in df.columns for col in required_cols):
                print(f"[WARNING] Skipping {filepath} - missing required columns")
                continue
            
            df_subset = df[required_cols].copy()
            df_subset['sample_id'] = sample_id
            all_data.append(df_subset)
            
        except Exception as e:
            print(f"[ERROR] Failed to read {filepath}: {e}")
            continue
    
    if not all_data:
        print("[ERROR] No valid data files found. Exiting.")
        sys.exit(1)
    
    # Combine all data
    combined_df = pd.concat(all_data, ignore_index=True)
    print(f"[INFO] Loaded {len(combined_df)} gene-sample pairs from {len(all_data)} sample(s)")
    
    # Group by gene and calculate comprehensive statistics
    gene_stats = combined_df.groupby('gene_name').agg({
        'est_counts': ['mean', 'median', 'std', calculate_standard_error, calculate_cv, 'count'],
        'gsnap_counts': ['mean', 'median', 'std', calculate_standard_error, calculate_cv]
    }).reset_index()
    
    # Flatten column names
    gene_stats.columns = [
        'gene_name',
        'kallisto_mean', 'kallisto_median', 'kallisto_std', 'kallisto_se', 'kallisto_cv', 'sample_count',
        'gsnap_mean', 'gsnap_median', 'gsnap_std', 'gsnap_se', 'gsnap_cv'
    ]
    
    # Calculate additional metrics
    gene_stats['fold_change'] = np.where(
        gene_stats['kallisto_mean'] > 0,
        gene_stats['gsnap_mean'] / gene_stats['kallisto_mean'],
        np.nan
    )
    gene_stats['log2_fold_change'] = np.log2(gene_stats['fold_change'])
    gene_stats['total_se'] = gene_stats['kallisto_se'] + gene_stats['gsnap_se']
    gene_stats['mean_expression'] = (gene_stats['kallisto_mean'] + gene_stats['gsnap_mean']) / 2
    gene_stats['diff_expression'] = gene_stats['gsnap_mean'] - gene_stats['kallisto_mean']
    
    print(f"[INFO] Total unique genes: {len(gene_stats)}")
    
    # Filter genes
    gene_stats_filtered = gene_stats[gene_stats['sample_count'] >= 2].copy()
    print(f"[INFO] Genes in 2+ samples: {len(gene_stats_filtered)}")
    
    gene_stats_filtered = gene_stats_filtered[
        (gene_stats_filtered['kallisto_mean'] > 0) | 
        (gene_stats_filtered['gsnap_mean'] > 0)
    ]
    print(f"[INFO] Genes with non-zero expression: {len(gene_stats_filtered)}")
    
    if len(gene_stats_filtered) == 0:
        print("[ERROR] No genes with sufficient data for plotting. Exiting.")
        sys.exit(1)
    
    # Log transformation
    gene_stats_filtered['log_kallisto_mean'] = np.log10(gene_stats_filtered['kallisto_mean'] + 1)
    gene_stats_filtered['log_gsnap_mean'] = np.log10(gene_stats_filtered['gsnap_mean'] + 1)
    gene_stats_filtered['log_kallisto_se'] = (
        gene_stats_filtered['kallisto_se'] / 
        ((gene_stats_filtered['kallisto_mean'] + 1) * np.log(10))
    )
    gene_stats_filtered['log_gsnap_se'] = (
        gene_stats_filtered['gsnap_se'] / 
        ((gene_stats_filtered['gsnap_mean'] + 1) * np.log(10))
    )
    
    # Calculate correlations
    mask_nonzero = (gene_stats_filtered['kallisto_mean'] > 0) & (gene_stats_filtered['gsnap_mean'] > 0)
    pearson_corr, pearson_pval = stats.pearsonr(
        gene_stats_filtered.loc[mask_nonzero, 'kallisto_mean'],
        gene_stats_filtered.loc[mask_nonzero, 'gsnap_mean']
    )
    spearman_corr, spearman_pval = stats.spearmanr(
        gene_stats_filtered.loc[mask_nonzero, 'kallisto_mean'],
        gene_stats_filtered.loc[mask_nonzero, 'gsnap_mean']
    )
    
    # ========== PLOT 1: MAIN SCATTER PLOT WITH ERROR BARS ==========
    print("[INFO] Creating main scatterplot with error bars...")
    fig, ax = plt.subplots(figsize=(14, 11))
    
    ax.errorbar(
        gene_stats_filtered['log_kallisto_mean'],
        gene_stats_filtered['log_gsnap_mean'],
        xerr=gene_stats_filtered['log_kallisto_se'],
        yerr=gene_stats_filtered['log_gsnap_se'],
        fmt='o',
        alpha=0.5,
        markersize=4,
        ecolor='gray',
        elinewidth=1.5,
        capsize=2,
        capthick=1,
        label='Genes (with SE)'
    )
    
    # Best fit line
    x = gene_stats_filtered['log_kallisto_mean'].values.reshape(-1, 1)
    y = gene_stats_filtered['log_gsnap_mean'].values.reshape(-1, 1)
    model = LinearRegression().fit(x, y)
    predicted = model.predict(x)
    r_squared = model.score(x, y)
    
    ax.plot(
        gene_stats_filtered['log_kallisto_mean'],
        predicted,
        color='red',
        linewidth=3,
        label=f'Best Fit (R²={r_squared:.3f})'
    )
    
    # Identity line
    min_val = min(gene_stats_filtered['log_kallisto_mean'].min(), 
                  gene_stats_filtered['log_gsnap_mean'].min())
    max_val = max(gene_stats_filtered['log_kallisto_mean'].max(),
                  gene_stats_filtered['log_gsnap_mean'].max())
    ax.plot([min_val, max_val], [min_val, max_val], 
            'k--', linewidth=2, alpha=0.6, label='Identity (y=x)')
    
    ax.set_xlabel("Log10(Mean Kallisto Expression)", fontsize=14, fontweight='bold')
    ax.set_ylabel("Log10(Mean GSNAP Expression)", fontsize=14, fontweight='bold')
    ax.set_title(
        f"Kallisto vs. GSNAP: Mean Gene Expression Across {len(all_data)} Samples\n"
        "(Error bars represent Standard Error)",
        fontsize=15, fontweight='bold', pad=20
    )
    ax.legend(loc='upper left', fontsize=12, framealpha=0.95)
    ax.grid(True, alpha=0.3, linestyle='--')
    plt.tight_layout()
    plt.savefig(args.output_plot, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"[SUCCESS] Main plot saved to {args.output_plot}")
    
    # ========== PLOT 2: ZOOMED ERROR BAR PLOT (Top 50 genes) ==========
    print("[INFO] Creating zoomed error bar plot...")
    top_50 = gene_stats_filtered.nlargest(50, 'mean_expression')
    
    fig, ax = plt.subplots(figsize=(14, 10))
    ax.errorbar(
        top_50['log_kallisto_mean'],
        top_50['log_gsnap_mean'],
        xerr=top_50['log_kallisto_se'],
        yerr=top_50['log_gsnap_se'],
        fmt='o',
        alpha=0.7,
        markersize=8,
        ecolor='darkgray',
        elinewidth=2,
        capsize=4,
        capthick=1.5,
        label='Top 50 Expressed Genes'
    )
    
    # Add gene labels for top 10
    top_10 = top_50.nlargest(10, 'mean_expression')
    for idx, row in top_10.iterrows():
        ax.annotate(
            row['gene_name'],
            (row['log_kallisto_mean'], row['log_gsnap_mean']),
            xytext=(5, 5),
            textcoords='offset points',
            fontsize=9,
            alpha=0.8,
            bbox=dict(boxstyle='round,pad=0.3', facecolor='yellow', alpha=0.3)
        )
    
    ax.plot([min_val, max_val], [min_val, max_val], 
            'k--', linewidth=2, alpha=0.6, label='Identity (y=x)')
    
    ax.set_xlabel("Log10(Mean Kallisto Expression)", fontsize=13, fontweight='bold')
    ax.set_ylabel("Log10(Mean GSNAP Expression)", fontsize=13, fontweight='bold')
    ax.set_title(
        f"Top 50 Expressed Genes - Error Bars Highlighted\n(Sample Count: {len(all_data)})",
        fontsize=14, fontweight='bold', pad=15
    )
    ax.legend(loc='upper left', fontsize=11)
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(args.output_errorbar_zoom, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"[SUCCESS] Zoomed plot saved to {args.output_errorbar_zoom}")
    
    # ========== PLOT 3: BLAND-ALTMAN PLOT ==========
    print("[INFO] Creating Bland-Altman plot...")
    fig, ax = plt.subplots(figsize=(14, 10))
    
    mean_expr = gene_stats_filtered['mean_expression']
    diff_expr = gene_stats_filtered['diff_expression']
    
    ax.scatter(mean_expr, diff_expr, alpha=0.5, s=20, c='blue')
    
    # Mean difference line
    mean_diff = diff_expr.mean()
    ax.axhline(mean_diff, color='red', linestyle='-', linewidth=2, 
               label=f'Mean Difference = {mean_diff:.2f}')
    
    # ±1.96 SD lines (95% limits of agreement)
    std_diff = diff_expr.std()
    ax.axhline(mean_diff + 1.96*std_diff, color='red', linestyle='--', linewidth=1.5,
               label=f'+1.96 SD = {mean_diff + 1.96*std_diff:.2f}')
    ax.axhline(mean_diff - 1.96*std_diff, color='red', linestyle='--', linewidth=1.5,
               label=f'-1.96 SD = {mean_diff - 1.96*std_diff:.2f}')
    ax.axhline(0, color='black', linestyle='-', linewidth=1, alpha=0.3)
    
    ax.set_xlabel("Mean Expression [(Kallisto + GSNAP) / 2]", fontsize=13, fontweight='bold')
    ax.set_ylabel("Difference (GSNAP - Kallisto)", fontsize=13, fontweight='bold')
    ax.set_title(
        f"Bland-Altman Plot: Method Agreement Analysis\n(N={len(gene_stats_filtered)} genes, {len(all_data)} samples)",
        fontsize=14, fontweight='bold', pad=15
    )
    ax.legend(loc='best', fontsize=11)
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(args.output_bland_altman, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"[SUCCESS] Bland-Altman plot saved to {args.output_bland_altman}")
    
    # ========== PLOT 4: TOP VARIABLE GENES ==========
    print("[INFO] Creating top variable genes plot...")
    top_variable = gene_stats_filtered.nlargest(20, 'total_se')
    
    fig, ax = plt.subplots(figsize=(14, 10))
    
    # Create bar plot
    x_pos = np.arange(len(top_variable))
    width = 0.35
    
    bars1 = ax.bar(x_pos - width/2, top_variable['kallisto_se'], width, 
                   label='Kallisto SE', alpha=0.8, color='steelblue')
    bars2 = ax.bar(x_pos + width/2, top_variable['gsnap_se'], width,
                   label='GSNAP SE', alpha=0.8, color='coral')
    
    ax.set_xlabel('Gene Name', fontsize=13, fontweight='bold')
    ax.set_ylabel('Standard Error', fontsize=13, fontweight='bold')
    ax.set_title(
        f'Top 20 Most Variable Genes (Highest Standard Error)\nAcross {len(all_data)} Samples',
        fontsize=14, fontweight='bold', pad=15
    )
    ax.set_xticks(x_pos)
    ax.set_xticklabels(top_variable['gene_name'], rotation=45, ha='right')
    ax.legend(fontsize=11)
    ax.grid(True, alpha=0.3, axis='y')
    plt.tight_layout()
    plt.savefig(args.output_top_variable, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"[SUCCESS] Top variable genes plot saved to {args.output_top_variable}")
    
    # ========== PLOT 5: DISTRIBUTION PLOTS ==========
    print("[INFO] Creating distribution plots...")
    fig, axes = plt.subplots(2, 2, figsize=(16, 12))
    
    # Plot 1: Kallisto expression distribution
    axes[0, 0].hist(gene_stats_filtered['log_kallisto_mean'], bins=50, 
                    alpha=0.7, color='steelblue', edgecolor='black')
    axes[0, 0].set_xlabel('Log10(Mean Kallisto Expression)', fontweight='bold')
    axes[0, 0].set_ylabel('Frequency', fontweight='bold')
    axes[0, 0].set_title('Distribution of Kallisto Expression', fontweight='bold', fontsize=12)
    axes[0, 0].grid(True, alpha=0.3)
    
    # Plot 2: GSNAP expression distribution
    axes[0, 1].hist(gene_stats_filtered['log_gsnap_mean'], bins=50,
                    alpha=0.7, color='coral', edgecolor='black')
    axes[0, 1].set_xlabel('Log10(Mean GSNAP Expression)', fontweight='bold')
    axes[0, 1].set_ylabel('Frequency', fontweight='bold')
    axes[0, 1].set_title('Distribution of GSNAP Expression', fontweight='bold', fontsize=12)
    axes[0, 1].grid(True, alpha=0.3)
    
    # Plot 3: Standard Error distribution
    axes[1, 0].hist(gene_stats_filtered['kallisto_se'], bins=50,
                    alpha=0.7, color='steelblue', edgecolor='black', label='Kallisto SE')
    axes[1, 0].hist(gene_stats_filtered['gsnap_se'], bins=50,
                    alpha=0.7, color='coral', edgecolor='black', label='GSNAP SE')
    axes[1, 0].set_xlabel('Standard Error', fontweight='bold')
    axes[1, 0].set_ylabel('Frequency', fontweight='bold')
    axes[1, 0].set_title('Distribution of Standard Errors', fontweight='bold', fontsize=12)
    axes[1, 0].legend()
    axes[1, 0].grid(True, alpha=0.3)
    
    # Plot 4: Fold change distribution
    fc_filtered = gene_stats_filtered[np.isfinite(gene_stats_filtered['log2_fold_change'])]
    axes[1, 1].hist(fc_filtered['log2_fold_change'], bins=50,
                    alpha=0.7, color='purple', edgecolor='black')
    axes[1, 1].axvline(0, color='red', linestyle='--', linewidth=2, label='No change')
    axes[1, 1].set_xlabel('Log2 Fold Change (GSNAP/Kallisto)', fontweight='bold')
    axes[1, 1].set_ylabel('Frequency', fontweight='bold')
    axes[1, 1].set_title('Distribution of Fold Changes', fontweight='bold', fontsize=12)
    axes[1, 1].legend()
    axes[1, 1].grid(True, alpha=0.3)
    
    plt.suptitle(f'Expression and Variability Distributions ({len(all_data)} samples)', 
                 fontsize=15, fontweight='bold', y=0.995)
    plt.tight_layout()
    plt.savefig(args.output_distributions, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"[SUCCESS] Distribution plots saved to {args.output_distributions}")
    
    # ========== EXPORT GENE-LEVEL STATISTICS ==========
    print("[INFO] Exporting gene-level statistics...")
    gene_stats_export = gene_stats_filtered[[
        'gene_name', 'sample_count',
        'kallisto_mean', 'kallisto_median', 'kallisto_std', 'kallisto_se', 'kallisto_cv',
        'gsnap_mean', 'gsnap_median', 'gsnap_std', 'gsnap_se', 'gsnap_cv',
        'mean_expression', 'diff_expression', 'fold_change', 'log2_fold_change', 'total_se'
    ]].copy()
    
    gene_stats_export = gene_stats_export.sort_values('total_se', ascending=False)
    gene_stats_export.to_csv(args.output_gene_stats, sep='\t', index=False, float_format='%.4f')
    print(f"[SUCCESS] Gene-level stats saved to {args.output_gene_stats}")
    
    # ========== GENERATE COMPREHENSIVE SUMMARY ==========
    summary_stats = f"""
{'='*80}
AGGREGATE KALLISTO vs GSNAP ANALYSIS - COMPREHENSIVE REPORT
{'='*80}

DATASET SUMMARY:
----------------
Total samples processed: {len(all_data)}
Total unique genes: {len(gene_stats)}
Genes in 2+ samples: {len(gene_stats_filtered)}
Genes with non-zero expression: {len(gene_stats_filtered)}

CORRELATION STATISTICS:
-----------------------
Pearson Correlation:  {pearson_corr:.4f} (p-value: {pearson_pval:.2e})
Spearman Correlation: {spearman_corr:.4f} (p-value: {spearman_pval:.2e})
R² (goodness of fit): {r_squared:.4f}
Linear regression slope: {model.coef_[0][0]:.4f}
Linear regression intercept: {model.intercept_[0]:.4f}

EXPRESSION SUMMARY (across all samples):
-----------------------------------------
Kallisto:
  - Mean expression: {gene_stats_filtered['kallisto_mean'].mean():.2f}
  - Median expression: {gene_stats_filtered['kallisto_median'].mean():.2f}
  - Std deviation: {gene_stats_filtered['kallisto_std'].mean():.2f}
  - Average standard error: {gene_stats_filtered['kallisto_se'].mean():.2f}
  - Average CV%: {gene_stats_filtered['kallisto_cv'].mean():.2f}%

GSNAP:
  - Mean expression: {gene_stats_filtered['gsnap_mean'].mean():.2f}
  - Median expression: {gene_stats_filtered['gsnap_median'].mean():.2f}
  - Std deviation: {gene_stats_filtered['gsnap_std'].mean():.2f}
  - Average standard error: {gene_stats_filtered['gsnap_se'].mean():.2f}
  - Average CV%: {gene_stats_filtered['gsnap_cv'].mean():.2f}%

METHOD AGREEMENT (Bland-Altman):
---------------------------------
Mean difference (GSNAP - Kallisto): {mean_diff:.2f}
Standard deviation of differences: {std_diff:.2f}
95% Limits of Agreement: [{mean_diff - 1.96*std_diff:.2f}, {mean_diff + 1.96*std_diff:.2f}]

FOLD CHANGE ANALYSIS:
---------------------
Median fold change (GSNAP/Kallisto): {gene_stats_filtered['fold_change'].median():.2f}
Genes with GSNAP > Kallisto (>2-fold): {(gene_stats_filtered['fold_change'] > 2).sum()}
Genes with Kallisto > GSNAP (>2-fold): {(gene_stats_filtered['fold_change'] < 0.5).sum()}

TOP 20 GENES WITH HIGHEST VARIABILITY (by combined SE):
--------------------------------------------------------
"""
    
    top_20_variable = gene_stats_filtered.nlargest(20, 'total_se')[[
        'gene_name', 'sample_count',
        'kallisto_mean', 'kallisto_se', 'kallisto_cv',
        'gsnap_mean', 'gsnap_se', 'gsnap_cv'
    ]]
    
    summary_stats += "\n" + top_20_variable.to_string(index=False, float_format='%.2f')
    summary_stats += f"\n\n{'='*80}\n"
    summary_stats += f"\nOUTPUT FILES GENERATED:\n"
    summary_stats += f"  - Main scatter plot: {args.output_plot}\n"
    summary_stats += f"  - Bland-Altman plot: {args.output_bland_altman}\n"
    summary_stats += f"  - Zoomed error bar plot: {args.output_errorbar_zoom}\n"
    summary_stats += f"  - Top variable genes plot: {args.output_top_variable}\n"
    summary_stats += f"  - Distribution plots: {args.output_distributions}\n"
    summary_stats += f"  - Gene-level statistics: {args.output_gene_stats}\n"
    summary_stats += f"  - Summary statistics: {args.output_stats}\n"
    summary_stats += f"\n{'='*80}\n"
    
    with open(args.output_stats, 'w') as f:
        f.write(summary_stats)
    
    print(f"[SUCCESS] Summary statistics saved to {args.output_stats}")
    print("\n" + summary_stats)

if __name__ == "__main__":
    main()
