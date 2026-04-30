import math
import hail as hl

import uuid
import pandas as pd

def ohe_arrays(
    list_columns, dict_of_codings, table, drop_cols=True,
    batch_size=100, checkpoint_prefix="tmp/ohe_checkpoint_"
):
    # Sprawdzenie typów
    for col in list_columns:
        if not isinstance(table[col].dtype, hl.tarray):
            raise TypeError(f"Error: column '{col}' is not of array type")
    
    #pobranie słownika kodowania
    fields_metadata = pd.read_csv("pheno/feno_database/data/fields_metadata.csv")
    encoding_dict = fields_metadata.set_index("col_name")["encoding_id"]
    coding_dict = {}
    
    for col in list_columns:
        encoding_id = encoding_dict[col]
        coding_dict[col] = dict_of_codings[str(encoding_id)]
    
    
    # Tworzymy wskaźnik do batchowania
    i = 0
    n = len(list_columns)
    while i < n:
        current_batch = {}
        current_count = 0
        # Zacznij od obecnej kolumny i dołóż tyle rodzin OHE, ile się zmieści
        while i < n and current_count < batch_size:
            col = list_columns[i]
            ohe_keys = list(coding_dict[col].keys())
            if current_count + len(ohe_keys) > batch_size and current_count > 0:
                # Nie mieszaj rodzin, zaczynaj nowy batch
                break
            # Dodaj rodzinę OHE
            for k in ohe_keys:
                current_batch[f"{col}_ohe{k}"] = table[col].contains(hl.int64(k))
            current_count += len(ohe_keys)
            i += 1

        # Teraz annotate tylko z tym batchowym dict (bazując na AKTUALNYM table!)
        table = table.annotate(**current_batch)
        checkpoint_path = f"{checkpoint_prefix}{i}_{uuid.uuid4().hex[:8]}.ht"
        table = table.checkpoint(checkpoint_path, overwrite=True)
        print(f"Checkpoint saved: {checkpoint_path}")

    if drop_cols:
        table = table.drop(*list_columns)
    return table

def ohe_integers(
    list_columns, dict_of_codings, table, drop_cols=True,
    batch_size=100, checkpoint_prefix="tmp/ohe_checkpoint_"
):
    # Sprawdzenie typów
    for col in list_columns:
        dtype = table[col].dtype
        if dtype not in [hl.tint32, hl.tint64, hl.tint]:
            raise TypeError(f"Error: column '{col}' is not of integer type")

    
    #pobranie słownika kodowania
    fields = pd.read_csv("pheno/feno_database/data/feno_features.tsv",sep = "\t")
    encoding_dict = fields.set_index("field_id")["encoding_id"]
    coding_dict = {}
    
    for col in list_columns:
        encoding_id = encoding_dict[int(col.split("_")[0][1:])]
        coding_dict[col] = dict_of_codings[str(encoding_id)]
    
    
    # Tworzymy wskaźnik do batchowania
    i = 0
    n = len(list_columns)
    while i < n:
        current_batch = {}
        current_count = 0
        # Zacznij od obecnej kolumny i dołóż tyle rodzin OHE, ile się zmieści
        while i < n and current_count < batch_size:
            col = list_columns[i]
            ohe_keys = list(coding_dict[col].keys())
            if current_count + len(ohe_keys) > batch_size and current_count > 0:
                # Nie mieszaj rodzin, zaczynaj nowy batch
                break
            # Dodaj rodzinę OHE
            for k in ohe_keys:
                current_batch[f"{col}_ohe{k}"] = table[col] == hl.int64(k)
            current_count += len(ohe_keys)
            i += 1

        # Teraz annotate tylko z tym batchowym dict (bazując na AKTUALNYM table!)
        table = table.annotate(**current_batch)
        checkpoint_path = f"{checkpoint_prefix}{i}_{uuid.uuid4().hex[:8]}.ht"
        table = table.checkpoint(checkpoint_path, overwrite=True)
        print(f"Checkpoint saved: {checkpoint_path}")

    if drop_cols:
        table = table.drop(*list_columns)
    return table