# DNA Mutation Analysis Toolkit
I created this project to explore how Python can be used in bioinformatics, particularly for analysing and comparing DNA sequences.
The idea was to build a simple tool that takes two DNA sequences — a reference sequence and a sample sequence — and checks for differences between them. While developing it, I also learned how libraries such as Biopython, Pandas and Matplotlib can be used to work with biological data.
## What Does This Project Do?
The toolkit compares two DNA sequences and provides basic analysis:
- Checks whether a DNA sequence contains valid nucleotides (A, T, G and C).
- Counts the number of each nucleotide.
- Calculates the GC content of both sequences.
- Uses Biopython for pairwise sequence alignment.
- Identifies potential substitutions, insertions and deletions.
- Generates a text report containing the analysis results.
- Exports mutation information into a CSV file.
- Creates graphs to compare nucleotide counts and GC content.
## Tools and Technologies
- **Python** – Main programming language.
- **Biopython** – Used for DNA sequence alignment.
- **Pandas** – Used to organise and export mutation results.
- **Matplotlib** – Used to create graphs.
- **Unittest** – Used to test the functions.
## Project Structure
```text
dna-mutation-analysis/
├── data/
│   ├── reference.txt
│   └── sample.txt
├── src/
│   ├── __init__.py
│   └── main.py
├── tests/
│   ├── __init__.py
│   └── test_dna.py
├── results/
├── README.md
└── requirements.txt
```
## Example
For testing, I used the following DNA sequences:
**Reference sequence:**
```text
ATGCTAGCTAGCTACG
```
**Sample sequence:**
```text
ATGCTAGATAGCTACG
```
The toolkit identifies a potential substitution at position 8:
- Reference nucleotide: C
- Sample nucleotide: A
- Mutation type: Substitution
## How to Run the Project
First, install the required libraries:
```bash
py -m pip install -r requirements.txt
```
Run the program from the main project folder:
```bash
py src/main.py
```
Run the automated tests:
```bash
py -m unittest discover -s tests -v
```
The reference and sample sequences can be changed in the files inside the `data` folder.
## Results
After running the program, the analysis results are saved in the `results` folder.
- `mutation_report.txt` – Contains the DNA analysis report.
- `mutation_results.csv` – Contains the detected mutation details.
- `nucleotide_comparison.png` – Compares nucleotide frequencies.
- `gc_content_comparison.png` – Compares GC content.
## Testing
I used Python's built-in `unittest` framework to check the main functions.
The project currently has seven automated tests covering DNA validation, nucleotide counting, GC content calculation, and mutation detection. All seven tests passed during my testing.
## What I Learned
Working on this project helped me understand how DNA sequences can be represented and analysed using Python. I also got practical experience with sequence alignment, handling biological data, creating visualisations and writing automated tests.
I plan to improve the toolkit further by adding FASTA file support, more detailed mutation analysis and integration with biological databases.
## Note
This is an educational bioinformatics project. Its mutation predictions depend on sequence alignment and should not be used for clinical or diagnostic purposes.