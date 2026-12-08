import os
import glob
import argparse
from math import comb
import pandas as pd
import numbers

def genotype_posteriors(n_reads, n_4qa, err=0.02, freq_a=0.5):
    """Posterior for A/A, A/B, B/B given n_4qa of n_reads called 4qA.
    freq_a: population 4qA allele frequency (placeholder, set for your cohort)"""
    k, n = n_4qa, n_reads
    # expected fraction of reads called 4qA under each genotype
    p_a = {"AA": 1 - err, "AB": 0.5, "BB": err}
    # Hardy-Weinberg priors from allele frequency
    prior = {"AA": freq_a**2, "AB": 2 * freq_a * (1 - freq_a), "BB": (1 - freq_a)**2}
    # binomial likelihood (comb term cancels out, so dropped)
    lik = {g: p**k * (1 - p)**(n - k) for g, p in p_a.items()}
    total = sum(prior[g] * lik[g] for g in p_a)
    return {g: prior[g] * lik[g] / total for g in p_a}

def sci_if_small(x):
    # leave strings, bools and ints alone
    if not isinstance(x, numbers.Real) or isinstance(x, (bool, int)):
        return x
    if x != 0 and abs(x) < 1e-3:
        return f"{x:.3e}"
    return f"{x:.4f}"

def predict_genotype(file, sample_name):
    # sample_name = os.path.basename(os.path.dirname(file))
    # print(sample_name)
    
    df = pd.read_csv(file, sep='\t')
    short_df = df[["ReadID", "strand", "ReadLabel", "Haplotype", "MappedEstimatedCopies", "FSHD1_status"]]
    
    short_df["MappedEstimatedCopies"] = short_df["MappedEstimatedCopies"].astype("float")
    
    # Num reads that are 4qs
    mask_4qs = ((short_df["MappedEstimatedCopies"] >= 3.00) & (short_df["ReadLabel"] == "Partial distal 4qA")) | ((short_df["MappedEstimatedCopies"] >= 3.00) & (short_df["ReadLabel"] == "Partial distal 4qB")) | (short_df["ReadLabel"] == "Complete 4qA") | (short_df["ReadLabel"] == "Complete 4qB")
    q4s_df = short_df[mask_4qs].copy()
    n_4qs = len(q4s_df["ReadID"].unique())
    
    # Num reads that are 4qAs
    mask_4qAs = ((short_df["MappedEstimatedCopies"] >= 3.00) & (short_df["ReadLabel"] == "Partial distal 4qA")) | (short_df["ReadLabel"] == "Complete 4qA")
    qA4s_df_morethan3 = short_df[mask_4qAs].copy()
    n_4qAs = len(qA4s_df_morethan3["ReadID"].unique())
    
    # Num reads that are 4qBs
    mask_4qBs = ((short_df["MappedEstimatedCopies"] >= 3.00) & (short_df["ReadLabel"] == "Partial distal 4qB")) | (short_df["ReadLabel"] == "Complete 4qB")
    qB4s_df_morethan3 = short_df[mask_4qBs].copy()
    n_4qBs = len(qB4s_df_morethan3["ReadID"].unique())

    genotype_probs = genotype_posteriors(n_4qs, n_4qAs)

    prob_2x4qBs = genotype_probs["BB"]
    prob_2x4qAs = genotype_probs["AA"]
    prob_AB = genotype_probs["AB"]
    
    new_rows = pd.DataFrame([
        {
            "samples": sample_name,
            "n_4qs": n_4qs,
            "n_4qAs": n_4qAs,
            "n_4qBs": n_4qBs,
            "Probability_of_two_4qBs": prob_2x4qBs,
            "Probability_of_two_4qAs": prob_2x4qAs,
            "Probability_of_4qA_4qB": prob_AB,
            "Genotype_prediction": max(genotype_probs, key=genotype_probs.get),
            "passed_2x4qBs_thresh": True if prob_2x4qBs >= 0.99 else False,
            "passed_2x4qAs_thresh": True if prob_2x4qAs >= 0.99 else False, #True if (1 - prob_2x4qBs) >= 0.99 else False,
            # "genotype_probability": genotype_prediction(prob_2x4qBs, prob_2x4qAs) #1 - prob_2x4qBs)
        }
    ])

    return new_rows

def predict_sample(file, output_tsv, sample_name):
    # sample_name = os.path.basename(os.path.dirname(file))
    predict_genotype(file, sample_name).to_csv(f"{output_tsv}", sep="\t", index=False, float_format="%.4g")

def cohort_prediction(cohort_path, output_tsv, sample_name):
    SUMMARY_TSVS = glob.glob(f"{cohort_path}/**/*mapped_features_summary.tsv", recursive=True)

    prob_df = pd.DataFrame(columns=['samples', 'n_4qs', 'n_4qAs', 'n_4qBs', "Probability_of_two_4qBs", "Probability_of_two_4qAs"])
    for file in SUMMARY_TSVS:
        new_rows = predict_genotype(file, sample_name)
        
        prob_df = pd.concat([prob_df, new_rows], ignore_index=True)

    prob_df.to_csv(f"{output_tsv}", sep="\t", index=False, float_format="%.4g")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Predict genotype probabilities from mapped features summary TSVs.")
    parser.add_argument("--cohort_path", type=str, default="/g/data/kr68/fshd/results_d4z4ling_3aug", help="Cohort name for the analysis.")
    parser.add_argument("--sample_tsv", type=str, default=None, help="Path to a single sample TSV file for prediction.")
    parser.add_argument("--sample_name", type=str, default=None, help="Sample name for the single sample TSV file.")
    parser.add_argument("--output_tsv", type=str, required=True, help="Path to the output TSV file.")

    args = parser.parse_args()

    output_tsv = args.output_tsv
    if args.sample_tsv:
        predict_sample(args.sample_tsv, output_tsv, args.sample_name)
    else:
        cohort_path = args.cohort_path
        cohort_prediction(cohort_path, output_tsv, args.sample_name)
        