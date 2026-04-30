import math

# Split a DataFrame into batches of size batch_size and save to CSV files
def save_batches_to_csv(df, output_path_prefix, batch_size=50):
    num_batches = math.ceil(len(df) / batch_size)
    for i in range(num_batches):
        batch = df.iloc[i * batch_size : (i + 1) * batch_size]
        batch.to_csv(f"{output_path_prefix}_batch_{i+1}.csv", index=False)


def fix_csv_file(input_path, output_path, expected_columns=3):
    """
    Fixes a CSV file where fields may contain extra commas (e.g., in 'title').
    Merges all fields between the first and last as a quoted string,
    but does not double quote if already quoted.
    """
    fixed_lines = []
    with open(input_path, 'r') as infile:
        for line in infile:
            line = line.strip()
            if not line:
                continue
            parts = line.split(',')
            if len(parts) > expected_columns:
                col_id = parts[0]
                merged = ','.join(parts[1:-1])
                short_col = parts[-1]
                # Only add quotes if not already quoted
                if merged.startswith('"') and merged.endswith('"'):
                    fixed_line = f'{col_id},{merged},{short_col}\n'
                else:
                    fixed_line = f'{col_id},"{merged}",{short_col}\n'
                fixed_lines.append(fixed_line)
            else:
                fixed_lines.append(line + '\n')
    with open(output_path, 'w') as outfile:
        outfile.writelines(fixed_lines)
