import re
from typing import List, Dict

config_abbreviation: str = "VEFGA"
config_experiment: int = 11
config_sequence: str = "MTDRQTDTAPSPSYHLLPGRRRTVDAAASRGQGPEPAPGGGVEGVGARGVALKLFVQLLGCSRFGGAVVRAGEAEPSGAARSASSGREEPQPEEGEEEEEKEEERGPQWRLGARKPGSWTGEAAVCADSAPAARAPQALARASGRGGRVARRGAEESGPPHSPSRRGSASRAGPGRASETMNFLLSWVHWSLALLLYLHHAKWSQAAPMAEGGGQNHHEVVKFMDVYQRSYCHPIETLVDIFQEYPDEIEYIFKPSCVPLMRCGGCCNDEGLECVPTEESNITMQIMRIKPHQGQHIGEMSFLQHNKCECRPKKDRARQEKKSVRGKGKGQKRKRKKSRYKSWSVPCGPCSERRKHLFVQDPQTCKCSCKNTDSRCKARQLELNERTCRCDKPRR"
config_outputFileName: str = "output" #DO NOT INCLUDE EXTENSION
config_fragmentLength: int = 20

def make_fragments(seq: str, abbr: str, experiment: int, frag_len: int) -> List[Dict]:
    # sanitize sequence
    seq = re.sub("[^A-Z]", "", seq.upper())
    n = len(seq)
    starts = list(range(1, n + 1, frag_len))
    ends = [min(start + frag_len - 1, n) for start in starts]
    frags = [seq[start-1:end] for start, end in zip(starts, ends)]

    fragments = []
    for i, (start, end, frag) in enumerate(zip(starts, ends, frags), 1):
        fragments.append({
            "fragment_id": f"EXP{experiment}_{abbr}_n{start}-c{end}",
            "experiment_id": experiment,
            "protein_abbrev": abbr,
            "fragment_index": i,
            "n_term_residue": start,
            "c_term_residue": end,
            "fragment_length": end - start + 1,
            "fragment_seq": frag
        })
    return fragments

frag_df = make_fragments(config_sequence, config_abbreviation, config_experiment, config_fragmentLength)

# Inspect

#To store our data, let's write it to a CSV file
with open(f"{config_outputFileName}.csv", "a+") as outputFile:

    #If the file is empty, then we want to add in headers
    outputFile.seek(0)
    print(outputFile.read(1))
    if(len(outputFile.read(1)) == 0):
        for key, value in frag_df[0].items():
            outputFile.write(f"{key},")

        outputFile.write("\n") 

    #now let's add in each value associated with key in the dictionary
    outputFile.seek(2)
    for indexDict in frag_df:
        for key, value in indexDict.items():
            outputFile.write(f"{value},")

        outputFile.write("\n")

