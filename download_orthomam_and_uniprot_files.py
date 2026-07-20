from bs4 import BeautifulSoup, SoupStrainer
from urllib.request import urlretrieve
from pathlib import Path
import gzip
import shutil

orthomam_link = "https://orthomam.mbb.cnrs.fr/orthomam_v12/cds/omm_filtered_AA_CDS/"
orthomam_save = "./input/orthomam/"

uniprot_link = "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz"
uniprot_zip_save = "./input/uniprot/uniprot_sprot.fasta.gz"
uniprot_save = "./input/uniprot/uniprot_sprot.fasta"

"""with open("orthomam_filtered_aa.html") as html_file:
    soup = BeautifulSoup(html_file, 'html.parser', parse_only = SoupStrainer('a'))

for line in soup:
    value = line.contents[0]
    if not Path(save + value).exists() and value[-5:] == "fasta":
        urlretrieve(orthomam_link + value, save + value)"""

urlretrieve(uniprot_link, uniprot_zip_save)

with gzip.open(uniprot_zip_save, 'rb') as f_in:
    with open(uniprot_save, 'wb') as f_out:
        shutil.copyfileobj(f_in, f_out)
