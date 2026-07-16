from bs4 import BeautifulSoup, SoupStrainer
from urllib.request import urlretrieve
from pathlib import Path

only_a_tags = SoupStrainer('a')
link = "https://orthomam.mbb.cnrs.fr/orthomam_v12/cds/omm_filtered_AA_CDS/"
save = "./AA_filtered/"

with open("orthomam_filtered_aa.html") as html_file:
    soup = BeautifulSoup(html_file, 'html.parser', parse_only=only_a_tags)

for line in soup:
    value = line.contents[0]
    if value[-5:] == "fasta" and not Path(save + value).exists():
        urlretrieve(link + value, save + value)