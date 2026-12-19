# RBPDock
<p align="center"> 🌸🌸🌸🌸🌸🌸🌸🌸🌸🌸🌸🌸🌸🌸🌸🌸🌸🌸🌸🌸</p>

<p align="center">
  <a href="#how-it-works"><img alt="⚙️ How it works" src="https://img.shields.io/badge/HOW%20IT%20WORKS-14213D?style=for-the-badge"></a>
  <a href="#current-status"><img alt="🌸 Current status" src="https://img.shields.io/badge/CURRENT%20STATUS-7B2CBF?style=for-the-badge"></a>
  <a href="#requirements"><img alt="✅ Requirements" src="https://img.shields.io/badge/REQUIREMENTS-F2A7C6?style=for-the-badge&labelColor=14213D"></a>
  <a href="#run"><img alt="🏁 Run" src="https://img.shields.io/badge/RUN-14213D?style=for-the-badge"></a>
  <a href="#project-layout"><img alt="📋 Project layout" src="https://img.shields.io/badge/PROJECT%20LAYOUT-7B2CBF?style=for-the-badge"></a>
  <a href="#notes-and-limitations"><img alt="📝 Notes and limitations" src="https://img.shields.io/badge/NOTES%20AND%20LIMITATIONS-F2A7C6?style=for-the-badge&labelColor=14213D"></a>
</p>

<a id="how-it-works"></a>
## ⚙️ How it works


<a id="current-status"></a>
## 🌸 Current status


<a id="requirements"></a>
## ✅ Requirements
#### Install dependencies via requirements.txt:
```sh
pip install -r requirements.txt
```

#### Download the required csv:
```sh
python download_phage_csv.py
```

The default output is `phagedive_ecoli_phages.csv`. Records are filtered to Escherichia coli hosts and include Type cycle, Type phage, Morphotype, Plaque Description, and FASTA sequence data in the `Phage sequences` column. 
Phages for which no sequence can be retrieved are omitted. `excluded_phages.txt` contains the number of excluded phages as well as their names.

#### Download the required csv (Alternatives):
```sh
python download_phage_csv.py --output results.csv --excluded-output excluded_phages.txt  # do not create the excluded_phages.txt file
```
```sh
python download_phage_csv.py --limit 10  # process only 10 matching rows
```


<a id="run"></a>
## 🏁 Run


<a id="project-layout"></a>
## 📋 Project layout


<a id="notes-and-limitations"></a>
## 📝 Notes and limitations
