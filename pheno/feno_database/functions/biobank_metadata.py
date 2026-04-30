import requests
from bs4 import BeautifulSoup
import pandas as pd
import re

def get_coding_table(coding_id):
    url = f"https://biobank.ndph.ox.ac.uk/showcase/coding.cgi?id={coding_id}"

    response = requests.get(url)
    response.raise_for_status()

    soup = BeautifulSoup(response.text, 'html.parser')

    tables = soup.find_all('table')

    target_table = None
    for table in tables:
        headers = table.find_all('th')
        if headers and len(headers) >= 2:
            if headers[0].text.strip() == "Coding" and headers[1].text.strip() == "Meaning":
                target_table = table
                break

    data = []
    if target_table:
        for row in target_table.find_all('tr')[1:]:  # pomijamy nagłówek
            cells = row.find_all('td')
            if len(cells) == 2:
                coding = cells[0].text.strip()
                meaning = cells[1].text.strip()
                data.append((coding, meaning))

    df = pd.DataFrame(data, columns=['Coding', 'Meaning'])
    return df

def org_col(col_name):
    pattern = r'^p\d+(?:_i\d+)?(?:_a\d+)?$'
    return bool(re.match(pattern, col_name))