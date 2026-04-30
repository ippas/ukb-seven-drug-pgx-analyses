import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import hail as hl
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages
from scipy.cluster.hierarchy import linkage, leaves_list


fields = pd.read_csv("pheno/feno_database/data/feno_features.tsv",sep="\t",index_col=0)
fields_metadata = pd.read_csv("pheno/feno_database/data/fields_metadata.csv",index_col=0)

def get_id(col_name):
    if isinstance(col_name, str):
        return int(col_name.split("_")[0][1:])
    elif isinstance(col_name, list):
        return [int(x.split("_")[0][1:]) for x in col_name]
    else:
        raise TypeError("col_name must be a string or a list of strings")
        
def get_title(col_name):
    col_id = get_id(col_name)
    dictionary = fields.set_index("field_id")["title"].to_dict()
    return dictionary[col_id]

def get_encoding(col_name):
    col_id = get_id(col_name)
    dictionary = fields.set_index("field_id")["encoding_id"].to_dict()
    return dictionary[col_id]



def histograms(columns, table, n_bins=60):
    """
    Draws histograms for selected columns of a Hail Table using the same number of bins for each column.

    Args:
        columns (list): List of column names to plot.
        table (hl.Table): Hail Table containing the data.
        n_bins (int): Number of bins for histograms (default is 60).
    """
    # Aggregate min and max for all columns at once
    min_max_aggs = {col: (hl.agg.min(table[col]), hl.agg.max(table[col])) for col in columns}
    min_max_results = table.aggregate(min_max_aggs)
    
    # Prepare histogram aggregations for all columns at once, using the previously computed min/max
    hist_aggs = {
        col: hl.agg.hist(table[col], min_max_results[col][0], min_max_results[col][1], n_bins)
        for col in columns
    }
    hist_results = table.aggregate(hist_aggs)
    
    for col in columns:
        hist_data = hist_results[col]
        bin_edges = list(hist_data.bin_edges)
        bin_freq = list(hist_data.bin_freq)
        n_smaller = hist_data.n_smaller
        n_larger = hist_data.n_larger

        bin_centers = [(bin_edges[i] + bin_edges[i+1]) / 2 for i in range(len(bin_freq))]
        expanded_data = np.repeat(bin_centers, bin_freq)

        # Add n_smaller and n_larger as values outside the bins, if present
        if n_smaller > 0:
            expanded_data = np.concatenate((np.full(n_smaller, bin_edges[0] - 1), expanded_data))
        if n_larger > 0:
            expanded_data = np.concatenate((expanded_data, np.full(n_larger, bin_edges[-1] + 1)))

        plt.figure(figsize=(12, 6))
        sns.histplot(expanded_data, bins=bin_edges, kde=False, edgecolor="black")

        plt.xlabel(col)
        plt.ylabel("Frequency")
        plt.title(f"Histogram of {col}")
        plt.xticks(rotation=45)
        plt.tight_layout()
        plt.show()

        




def binary_barplots_to_pdf(table, columns, coding_dict, pdf_path):
    """
    Create a single-page PDF with barplots of binary (boolean) variables from the provided list of columns.
    Only columns of type bool will be processed.
    Arranges plots in a 4x3 grid (12 plots per page).
    """
    # Select only Hail tbool columns that exist in 'columns'
    bool_columns = [col for col in columns if table.row.dtype[col] == hl.tbool]
    
    if not bool_columns:
        print("No boolean columns found among the provided columns.")
        return

    # Aggregate counts for each boolean column
    binary_counts = table.aggregate(
        hl.struct(**{
            col: hl.agg.counter(table[col])
            for col in bool_columns
        })
    )

    sns.set(style="whitegrid")
    plots_per_row = 3
    plots_per_col = 4
    plots_per_page = plots_per_row * plots_per_col
    total_plots = len(bool_columns)
    total_pages = (total_plots + plots_per_page - 1) // plots_per_page

    with PdfPages(pdf_path) as pdf:
        for page in range(total_pages):
            fig, axes = plt.subplots(plots_per_col, plots_per_row, figsize=(15, 20))
            axes = axes.flatten()
            start = page * plots_per_page
            end = min(start + plots_per_page, total_plots)
            for ax, i in zip(axes, range(start, end)):
                col = bool_columns[i]
                counts = binary_counts[col]
                counts_df = pd.DataFrame({'value': list(counts.keys()), 'count': list(counts.values())})
                counts_df['value'] = counts_df['value'].astype(str)
                sns.barplot(x="value", y="count", data=counts_df, ax=ax)
                # Set title as before
                if "_ohe" not in col:
                    ax.set_title(f"{col}: \n {get_title(col)[:50]}")
                else:
                    encoding_id = get_encoding(col)
                    if str(encoding_id) in coding_dict:
                        encoding_dict = coding_dict[str(encoding_id)]
                        code = col.split("_")[-1][3:]
                        meaning = encoding_dict.get(code, code)
                        ax.set_title(f"{col}: \n {get_title(col)[:50]} \n- {meaning}")
                    else:
                        ax.set_title(f"{col}: \n {get_title(col)[:50]}")
            # Remove unused axes
            for j in range(end - start, len(axes)):
                fig.delaxes(axes[j])
            fig.tight_layout(pad=4.0, w_pad=3.0, h_pad=4.0)
            pdf.savefig(fig)
            plt.close(fig)




def histograms_to_pdf(table, columns, pdf_path, n_bins=60, plots_per_row=3, plots_per_col=4):
    """
    Draws histograms for selected columns of a Hail Table and saves them to a multi-page PDF file.
    Plots are arranged in a grid (default 4x3 per page).

    Args:
        columns (list): List of column names to plot.
        table (hl.Table): Hail Table containing the data.
        pdf_path (str): Path to the output PDF file.
        n_bins (int): Number of bins for each histogram (default: 60).
        plots_per_row (int): Number of plots per row on a page (default: 3).
        plots_per_col (int): Number of plots per column on a page (default: 4).
    """
    # Aggregate min and max for all columns at once
    min_max_aggs = {col: (hl.agg.min(table[col]), hl.agg.max(table[col])) for col in columns}
    min_max_results = table.aggregate(min_max_aggs)
    
    # Prepare histogram aggregations for all columns at once
    hist_aggs = {
        col: hl.agg.hist(table[col], min_max_results[col][0], min_max_results[col][1], n_bins)
        for col in columns
    }
    hist_results = table.aggregate(hist_aggs)
    
    total_plots = len(columns)
    plots_per_page = plots_per_row * plots_per_col
    total_pages = (total_plots + plots_per_page - 1) // plots_per_page

    sns.set(style="whitegrid")

    with PdfPages(pdf_path) as pdf:
        for page in range(total_pages):
            fig, axes = plt.subplots(plots_per_col, plots_per_row, figsize=(15, 20))
            axes = axes.flatten()
            start = page * plots_per_page
            end = min(start + plots_per_page, total_plots)
            for ax, i in zip(axes, range(start, end)):
                col = columns[i]
                hist_data = hist_results[col]
                bin_edges = list(hist_data.bin_edges)
                bin_freq = list(hist_data.bin_freq)
                n_smaller = hist_data.n_smaller
                n_larger = hist_data.n_larger

                bin_centers = [(bin_edges[j] + bin_edges[j+1]) / 2 for j in range(len(bin_freq))]
                expanded_data = np.repeat(bin_centers, bin_freq)

                # Add n_smaller and n_larger as values outside the bins, if present
                if n_smaller > 0:
                    expanded_data = np.concatenate((np.full(n_smaller, bin_edges[0] - 1), expanded_data))
                if n_larger > 0:
                    expanded_data = np.concatenate((expanded_data, np.full(n_larger, bin_edges[-1] + 1)))

                sns.histplot(expanded_data, bins=bin_edges, kde=False, edgecolor="black", ax=ax)
                ax.set_title(f"Histogram of {col} \n {get_title(col)[:50]} ")
                ax.tick_params(axis='x', rotation=45)
            
            # Remove unused axes
            for j in range(end - start, len(axes)):
                fig.delaxes(axes[j])
            fig.tight_layout(pad=4.0, w_pad=3.0, h_pad=4.0)
            pdf.savefig(fig)
            plt.close(fig)


def plot_heatmap(cor_matrix, chosen_cols):
    """
    Plots a heatmap for the selected columns from the correlation matrix.

    Parameters:
        cor_matrix (pd.DataFrame): Full correlation matrix.
        chosen_cols (list): List of columns to include in the heatmap.
    """
    # Select submatrix for chosen columns
    submatrix = cor_matrix.loc[chosen_cols, chosen_cols]
    print(submatrix)
    plt.figure(figsize=(len(chosen_cols)*0.7 + 3, len(chosen_cols)*0.7 + 3))
    sns.heatmap(submatrix, annot=True, cmap="coolwarm", square=True,
            linewidths=0.5, cbar_kws={'label': 'Correlation'})
    plt.title('Correlation heatmap')
    plt.tight_layout()
    plt.show()
    
    

def plot_heatmap_cluster(cor_matrix, chosen_cols):
    """
    Plots a clustered heatmap for the selected columns from the correlation matrix using only matplotlib and scipy.
    Rows and columns are reordered according to hierarchical clustering.
    """
    # Select and convert submatrix to float
    submatrix = cor_matrix.loc[chosen_cols, chosen_cols].astype(float).copy()
    data = submatrix.values

    # Compute linkage (distance = 1 - correlation)
    # Ensure diagonal is 1 and values are in [-1, 1]
    np.fill_diagonal(data, 1.0)
    dist = 1 - data
    # Small fix: sometimes dist can have NaNs if data has NaNs, fill with 1
    dist = np.nan_to_num(dist, nan=1.0)
    # For clustering we need condensed distance (upper triangle, without diagonal)
    try:
        linkage_result = linkage(dist, method='average')
    except Exception:
        # If that fails (because matrix isn't condensed distance), cluster on rows
        linkage_result = linkage(dist, method='average', optimal_ordering=True)
    idx = leaves_list(linkage_result)

    # Reorder
    submatrix_clustered = submatrix.iloc[idx, idx]
    data_clustered = submatrix_clustered.values
    reordered_cols = submatrix_clustered.columns.tolist()

    # Plot heatmap
    fig, ax = plt.subplots(figsize=(len(reordered_cols)*0.7 + 3, len(reordered_cols)*0.7 + 3))
    cax = ax.imshow(data_clustered, cmap='coolwarm', vmin=-1, vmax=1)

    # Annotate values
    for i in range(data_clustered.shape[0]):
        for j in range(data_clustered.shape[1]):
            val = data_clustered[i, j]
            if not np.isnan(val):
                ax.text(j, i, f"{val:.2f}", ha='center', va='center', color='black')
    
    reordered_cols = [f'{col}: {get_title(col)[:25]}' for col in reordered_cols]
    
    ax.set_xticks(np.arange(len(reordered_cols)))
    ax.set_yticks(np.arange(len(reordered_cols)))
    ax.set_xticklabels(reordered_cols, rotation=45, ha='right')
    ax.set_yticklabels(reordered_cols)
    ax.set_title('Clustered correlation heatmap')
    fig.colorbar(cax, ax=ax, label='Correlation')
    plt.tight_layout()
    plt.show()


