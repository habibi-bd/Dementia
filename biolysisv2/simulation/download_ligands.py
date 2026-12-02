import os
import requests

os.makedirs("ligands", exist_ok=True)

# Emricasan (Caspase-6 inhibitor)
gene = "CASP6"
name = "Emricasan"
cid = "46216798"

filename = f"ligands/{gene}_{name}.sdf"
url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/SDF?record_type=3d"

print(f"Downloading {name} (CID: {cid})...")
response = requests.get(url)

if response.status_code == 200:
    with open(filename, "wb") as f:
        f.write(response.content)
    print(f"✅ Downloaded: {filename}")
else:
    print(f"❌ Failed. Status code: {response.status_code}")
