import pyspark
import dxpy
import hail as hl

from pyspark.sql.functions import col
from pyspark.sql.types import DateType
from functools import reduce

import pandas as pd

def list_columns(table, id_list):
    columns = list(table.row.keys())
    selected_columns = [i for i in columns if (i.split("_")[0])[1:] in [str(j) for j in id_list]]
    return selected_columns

def import_cols(id_list, to = "hail"):
    
    sc = pyspark.SparkContext.getOrCreate()
    spark = pyspark.sql.SparkSession.builder.getOrCreate()
    spark.conf.set("spark.sql.autoBroadcastJoinThreshold", "-1")
    
    #step 1 - creating a list of columns that contain subsequent participant_xxxx tables
    dispensed_database_name = dxpy.find_one_data_object(
        classname="database", name="app*", folder="/", name_mode="glob", describe=True
    )["describe"]["name"]
    spark.sql("USE " + dispensed_database_name)

    tables_df = spark.sql("SHOW TABLES")

    table_names = [row["tableName"] for row in tables_df.collect()]
    participant_table_names = [name for name in table_names if ("participant" in name and '_v' not in name)]
    #print(table_names)

    #There are 118 tables with data from participants. We will start by creating dictionary which contains information witch column we can find in each of them.
    id_table = dict()
    i=0
    for table in participant_table_names:
        id_table[table] = spark.sql("SELECT * FROM "+table ).limit(0).columns
        if i%10 == 0:
            print('ok'+str(i))
        i+=1
    print("end")
    
    #step 2
    selected_cols = dict()
    for table in id_table.keys():
        col_list = id_table[table]
        id_list_str = [str(i) for i in id_list]
        selected_cols[table]= [i for i in col_list if i.split("_")[0][1:] in id_list_str]

    #dropping unessesary keys from dictionary    
    selected_cols = {k: v for k, v in selected_cols.items() if v}
    print(selected_cols.keys())
    
    
    #step 3 creating tables
    tables_features = []

    for name in selected_cols.keys():
        print(name)
        k = spark.sql(f"""
            SELECT eid, {', '.join(selected_cols[name])}
            from {name}
            ORDER BY eid
                  """)
        date_columns = [field.name for field in k.schema.fields if isinstance(field.dataType, DateType)]
        for i in date_columns:
            k = k.withColumn(i, col(i).cast("string"))
        tables_features.append(k)
        
    # step 4 merging tables
    full_table = reduce(lambda df1, df2: df1.join(df2, on="eid", how="inner"), tables_features)
    
    if to == "hail":
        full_table = hl.Table.from_spark(full_table)
    if to == "pandas":
        #spark.conf.set("spark.sql.execution.arrow.pyspark.enabled", "true")
        full_table = full_table.toPandas()
    
    return full_table

try:
    fields = pd.read_csv("../data/feno_features.tsv",sep="\t",index_col=0)
except:
    fields = pd.read_csv("pheno/feno_database/data/feno_features.tsv",sep="\t",index_col=0)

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

def get_metadata(col_name,col):
    col_id = get_id(col_name)
    dictionary = fields.set_index("field_id")[col].to_dict()
    return dictionary[col_id]
    
def get_prefix(col_name):
    """Returns prefix for column name (everything except the last part after '_')"""
    return '_'.join(col_name.split('_')[:-1])

# Function to replace NaN with NA (missing)
def nan_to_na_expr(x):
    return hl.if_else(hl.is_nan(x), hl.missing(x.dtype), x)

def replace_nan_with_na(ht, cols):
    """
    Replaces all NaN values with NA (missing) in selected columns of a Hail Table.
    
    Args:
        ht (hl.Table): Hail Table to update.
        cols (list of str): List of column names to process.
    
    Returns:
        hl.Table: Updated Hail Table with NaNs replaced by NA in selected columns.
    """    
    # Build update expressions for all selected columns
    update_expr = {col: nan_to_na_expr(ht[col]) for col in cols}
    
    # Annotate table with updated columns
    return ht.annotate(**update_expr)

def import_table(tb_name, db_name,mt_table = False):
    db_uri = dxpy.find_one_data_object(name=f"{db_name}", classname="database")['id']
    path = f"dnax://{db_uri}/{tb_name}"
    if mt_table:
        return hl.read_matrix_table(path)
    else:
        return hl.read_table(path)
    
def get_cols_of_type(tables, types):
    return [
        col
        for t in tables
        for col in t.row
        if t.row[col].dtype in types
    ]