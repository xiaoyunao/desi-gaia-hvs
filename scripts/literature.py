"""Write the public paper benchmark to stdout for storage on the compute system."""

import csv
import re
import sys
from urllib.request import urlopen

from bs4 import BeautifulSoup

BHAT = "https://arxiv.org/html/2608.30063v1"
CAVIERES = "https://arxiv.org/abs/2601.19866"
DENG = "https://arxiv.org/abs/2604.21646"


def central_value(cell):
    annotation = cell.find("annotation")
    value = annotation.get_text() if annotation else cell.get_text(strip=True)
    match = re.search(r"-?\d+(?:\.\d+)?", value.replace(r"\,", ""))
    return float(match.group()) if match else ""


def bhat_rows():
    with urlopen(BHAT, timeout=60) as response:
        soup = BeautifulSoup(response.read(), "html.parser")
    table = next(
        table for table in soup.find_all("table")
        if table.find("tr") and "Gaia DR3 ID" in table.find("tr").get_text(" ", strip=True)
    )
    count = 0
    for row in table.find_all("tr"):
        cells = row.find_all("td")
        if len(cells) != 16 or not cells[0].get_text(strip=True).isdigit():
            continue
        index = int(cells[0].get_text(strip=True))
        source_id = int(cells[1].get_text(strip=True))
        category = cells[-1].get_text(strip=True)
        dist, rv, speed = map(central_value, (cells[5], cells[4], cells[10]))
        yield (f"Bhat-{index:02d}", source_id, "", category, dist, rv, speed, BHAT)
        count += 1
    if count != 53:
        raise ValueError(f"Expected 53 rows in Bhat's public appendix, found {count}")


def main():
    rows = [
        ("DESI-312", 4226880901740499200, "", "bound_gc", 4.78, -172, "", CAVIERES),
        ("DESI-HVS1", 1323614710521141120, 39632956725136475, "hvs", 3.77, "", 523, DENG),
        ("M13-control", 1328057527774422144, "", "distance_conflict", "", -249, "", BHAT),
        ("S5-HVS1", 6513109241989477504, "", "external_control", "", "", "",
         "https://arxiv.org/abs/1907.11725"),
    ]
    rows.extend(bhat_rows())
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("label", "source_id", "targetid", "category", "paper_distance_kpc",
                     "paper_rv_kms", "paper_speed_kms", "reference"))
    writer.writerows(rows)


if __name__ == "__main__":
    main()
