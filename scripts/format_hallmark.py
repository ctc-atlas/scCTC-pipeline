import csv
import os

input_csv = 'data/references/hallmark_pathways.csv'
gmt_out = 'data/references/hallmark.gmt'
long_csv_out = 'data/references/hallmark_genes.csv'

with open(input_csv, 'r', encoding='utf-8') as fin, \
     open(gmt_out, 'w', encoding='utf-8') as fgmt, \
     open(long_csv_out, 'w', encoding='utf-8') as flong:
     
     reader = csv.reader(fin)
     writer_long = csv.writer(flong)
     writer_long.writerow(['pathway', 'gene'])
     
     next(reader) # skip the messy header
     
     for row in reader:
         if not row or not row[0]: continue
         pathway = row[0].strip()
         link = row[1].strip()
         genes = [g.strip() for g in row[2:] if g.strip()]
         
         # Write GMT
         fgmt.write(f"{pathway}\t{link}\t" + "\t".join(genes) + "\n")
         
         # Write Long format
         for g in genes:
             writer_long.writerow([pathway, g])

os.remove(input_csv)
print("Transformation complete.")
