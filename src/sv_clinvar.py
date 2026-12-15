"""Resolve overlapping ClinVar records reproducibly and retain their evidence."""

import json


from sv_overlap import reciprocal_overlap


def clinvar_matches(reference, start, end):
    overlap = reciprocal_overlap(reference.START.to_numpy(), reference.END.to_numpy(), start, end)
    matches = reference.loc[overlap > 0.8, ["ALLELEID", "CLNSIG", "CLNDN"]].copy()
    if matches.empty:
        return "-", "-", "-", "no_match", "[]"

    matches = matches.fillna("-").astype(str)
    matches["overlap"] = overlap[overlap > 0.8]
    matches = matches.drop_duplicates().sort_values(
        ["overlap", "ALLELEID", "CLNSIG", "CLNDN"], ascending=[False, True, True, True]
    )
    evidence = json.dumps(matches.to_dict("records"), ensure_ascii=False, separators=(",", ":"))
    top = matches.iloc[0]
    labels = set(matches.CLNSIG) - {"-"}
    if len(labels) > 1:
        return "Conflicting matches", "-", "-", "disagreeing_labels", evidence
    if len(matches) > 1:
        if labels:
            top = matches.loc[matches.CLNSIG != "-"].iloc[0]
        status = "multiple_matches"
    else:
        status = "single_match"
    return top.CLNSIG, top.CLNDN, top.ALLELEID, status, evidence
