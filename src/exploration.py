"""Independent, offline research shortlist. Never write back to clinical tiers."""
from collections import defaultdict
from html import escape as e
from . import review_visual as vis

VERSION = "top3-qc-20261216.2"
LIMIT = 3
# A literature cue orders hypotheses only. It does not assign a mechanism,
# verify this allele or change the patient panel. Keys require all four fields.
CUES = {
    ("ITPR1", "MONDO:0011694", "AD", "DEL"):
        ("deletion_series", "PMID:21555639", "该亚型有大缺失报道，需复核本次外显子范围。"),
    ("PRPF31", "MONDO:0010828", "AD", "DEL"):
        ("deletion_series", "PMID:16636657", "已有缺失相关报道，需核实本次缺失的功能影响。"),
    ("PROM1", "MONDO:0012796", "AR", "DEL"):
        ("loss_model", "PMID:31199449", "优先核查隐性功能缺失模型，亚型仍需结合表型。"),
    ("PROM1", "MONDO:1040052", "AR", "DEL"):
        ("loss_model", "PMID:31199449", "核对隐性遗传和功能缺失证据。"),
    ("PROM1", "MONDO:0012983", "AR", "DEL"):
        ("loss_model", "PMID:31199449", "核对隐性遗传和功能缺失证据。"),
    ("PROM1", "MONDO:0011957", "AD", "DEL"):
        ("different_variant_class", "PMID:31199449", "已报道的显性错义机制不能直接外推至缺失。"),
    ("PROM1", "MONDO:1040053", "AD", "DEL"):
        ("different_variant_class", "PMID:31199449", "显性机制与本次缺失的关系待核。"),
}
SOFT = {"limited_technical", "gene_only", "check_X_ploidy", "check_second_allele_and_phase"}
TECH = {"high_confidence": "高", "limited_evidence": "有限", "exploratory": "探索级"}
PATTERN = {"broad": "各有表达组织的 TDR 普遍较高，难以据此定位。",
           "similar": "各组织 TDR 接近。", "variable": "组织间 TDR 存在差异。",
           "insufficient": "可比较的组织不足。"}
EXTRA = ("research_rank research_status disease_order cue cue_source cue_note "
         "linked_tissue linked_rank linked_group linked_tdr linked_affected_tpm "
         "linked_total_tpm linked_mods inheritance_note matched_hpo structure_note").split()


def coord(x):
    return tuple(x[k] for k in ("CHROM", "START", "END", "SVTYPE"))


def event(x):
    return "-".join(coord(x))


def gene_key(x):
    return coord(x) + (x["Call_ID"], x["SYMBOL"], x["ENSG"])


def reasons(x):
    return set(filter(None, x["reasons"].split(";")))


def inheritance_note(x):
    flags = reasons(x)
    if "check_second_allele_and_phase" in flags:
        return "单等位线索，需补第二等位及反式相位证据。"
    if "check_X_ploidy" in flags:
        return "需核实性染色体倍性及拷贝数。"
    if x["inheritance"] == "AR":
        return "纯合调用，需核对拷贝数及分离。" if x["gt"] == "1/1" else "已提供第二等位和反式证据，仍需复核。"
    if x["inheritance"] == "AD":
        return "核实剂量机制、家系分离和外显率。"
    return "遗传方式待核实。"


def enrich(x, rows, case, links):
    """Link gene-specific disease IDs to reference tissues even outside the top 3."""
    x.update(dict.fromkeys((f for f in EXTRA if f != "matched_hpo"), ""))
    x["inheritance_note"] = inheritance_note(x)
    x["research_status"] = "excluded"
    k = x["SYMBOL"].upper(), x["disease_id"], x["inheritance"], x["SVTYPE"]
    x["cue"], x["cue_source"], x["cue_note"] = CUES.get(k, ("", "", ""))
    if not x["disease_id"]:
        return
    for r in rows:
        if not r["eligible"]:
            continue
        for prefix, groups in links.items():
            if not r["tissue"].startswith(prefix):
                continue
            for group in groups:
                if x["disease_id"] in case.get("_reverse_groups", {}).get(group, ()):
                    x["linked_group"] = group
                    for field in ("tissue","rank","tdr","affected_tpm","total_tpm","mods"):
                        x["linked_"+field] = r[field]
                    return


def order_disease(x):
    # Clinical inputs, verified mechanism compatibility and allele class
    # precede broad association strength. MONDO number only breaks ties.
    mech = x["mechanism"] in ("HI", "biallelic_LoF")
    cited = x["cue"] in ("deletion_series", "loss_model")
    return (x["context"] != "disease_match", -len(x["matched_hpo"].split()),
            x["cue"] == "different_variant_class", not (mech or cited),
            not bool(x["tissue_group"]), not bool(x["linked_tissue"]),
            x["strength"] != "definitive", "check_second_allele_and_phase" in reasons(x),
            not x["hpo_check"], x["disease_id"], x["disease"], x["inheritance"], x["mechanism"])


def shortlist(profiles, candidates, shown, case, links):
    """Keep previously selected SV-gene pairs, fill by expression. Dedup genomic events."""
    by_gene = defaultdict(list)
    for x in candidates:
        enrich(x, profiles.get(gene_key(x), ()), case, links)
        if (case["sample_qc"] == "fail" or x["SVTYPE"] != "DEL"
                or x["technical"] not in TECH or x["af_status"] not in ("low_AF","unresolved")
                or x["score"] is None or x["affected_tpm"] < 1 or x["tdr"] <= .25
                or x["strength"] not in ("definitive","strong")
                or x["mechanism"] not in ("HI","biallelic_LoF","unknown")
                or reasons(x) - SOFT):
            continue
        by_gene[gene_key(x)].append(x)
    reserve = {gene_key(x): i for i,x in enumerate(shown)}
    def order_gene(key):
        x = by_gene[key][0]
        # Low MoDs is supporting evidence for dosage constraint. No imputation.
        supported = (x["mods"] is not None and 0 <= x["mods"] < .3
                     and x["inheritance"] == "AD")
        return (reserve.get(key,LIMIT), -x["score"], not supported,
                not bool(x["linked_tissue"]), event(x), x["SYMBOL"], x["ENSG"], x["Call_ID"])
    for items in by_gene.values():
        items.sort(key=order_disease)
        for idx,x in enumerate(items,1):
            x.update(disease_order=idx,research_status="below_limit")
    selected, seen = [], set()
    for key in sorted(by_gene,key=order_gene):
        items = by_gene[key]
        lead = items[0]
        if coord(lead) in seen:
            for x in items:
                x["research_status"] = "same_event"
            continue
        if len(selected) >= LIMIT:
            continue
        seen.add(coord(lead))
        selected.append(lead)
        for x in items:
            x.update(research_status="lead" if x is lead else "alternative",
                     research_rank=len(selected))
    return selected


def num(value):
    return "未评估" if value in (None,"") else f"{value:.3f}"


def tissue_line(x):
    if not x["linked_tissue"]:
        return "未找到满足表达门槛的组织与疾病组映射。"
    return (f'疾病组对照　{e(x["linked_group"])} · {e(x["linked_tissue"])}'
            f'（第 {x["linked_rank"]} 位，TDR {num(x["linked_tdr"])}，'
            f'受影响 / 总 TPM {num(x["linked_affected_tpm"])} / {num(x["linked_total_tpm"])}）')


def detail(x):
    note = x["cue_note"] or {"HI":"知识库提示单倍剂量不足，需核实本次影响。",
            "biallelic_LoF":"核查双等位功能缺失。"}.get(x["mechanism"],"本次缺失的致病机制尚未确认。")
    return (f'<p><strong>{e(x["disease"])}</strong>　{e(x["disease_id"])} · '
            f'{e(x["inheritance"])} · {e(x["strength"])}</p>'
            f'<p>{e(note)} {e(x["cue_source"])}　{e(x["inheritance_note"])}</p>')


def render(case, status, profiles, candidates, selected, chart, checks=()):
    auto = status["tissue"] == "AUTO"
    label = "55 个参考来源" if auto else "指定组织 · "+e(status["tissue"])
    qc = {"pass":"通过","fail":"未通过","not_assessed":"未提供"}[case["sample_qc"]]
    parts = [f'<article id="reverse"><header><b>Patho<i>SV</i></b><span>{e(status["sample_alias"])} · {label} · 科研版</span></header>',
             '<h1>科研探索 Top 3</h1><p>每个名次对应一个 SV。经补充频率和技术复核后，先保留原优先线索，再按表达联合分补充候选。名次指复核顺序，不代表患病概率或临床分级。</p>',
             vis.blocks([("复算的缺失–基因对",len(profiles)),("探索候选",len(selected)),("实验室质控",qc)])]
    if case.get("disease") or case.get("hpo"):
        parts.append('<p class="muted">已限定输入疾病或表型范围。其他疾病组的关联不进入本次排序。</p>')
    if case["sample_qc"] == "fail":
        parts.append('<div class="call warn">样本质控未通过，暂停展示探索建议。</div>')
    elif not selected:
        parts.append('<div class="call">没有同时满足表达、技术和疾病关联要求的候选。请核对完整结果及检测范围。</div>')
    if selected:
        parts.append('<div class="sc"><table><thead><tr><th>排名 / 基因</th><th>候选疾病</th><th>参考来源</th><th>TDR</th><th>受影响 TPM</th></tr></thead><tbody>')
        for x in selected:
            n=x["research_rank"]
            parts.append(f'<tr><td><a href="#lead{n}"><strong>{n}　{e(x["SYMBOL"])}</strong></a></td>'
                         f'<td>{e(x["disease"])}</td><td>{e(x["tissue"])}</td><td>{num(x["tdr"])}</td>'
                         f'<td>{num(x["affected_tpm"])}</td></tr>')
        parts.append('</tbody></table></div>')
    parts.append('<p class="safety">仅使用参考表达谱。表达最高的组织或细胞系不一定对应受累器官。关联强度描述基因与疾病的关系，无法单独判断本次 SV 或精确亚型。</p></article>')
    for x in selected:
        k = gene_key(x)
        n = x["research_rank"]
        related = sorted((y for y in candidates if gene_key(y)==k and y["research_status"]=="alternative"),
                         key=lambda y:y["disease_order"])
        origin = "原优先线索" if any(y["disposition"]=="shown" for y in [x,*related]) else "补充探索"
        parts.append(f'<article id="lead{n}" data-sv="{e(event(x))}" data-gene="{e(x["SYMBOL"])}">'
                     f'<header><b>#{n}　{e(x["SYMBOL"])}</b><span>{origin}　/　{e(status["sample_alias"])}</span></header>'
                     f'<h2>{e(event(x))}　·　{e(x["gt"])}</h2>'+detail(x))
        flags = ["技术支持"+TECH[x["technical"]], "频率未定" if x["af_status"]=="unresolved" else "通过低频筛查",
                 "深度支持" if x["rd_state"]=="supports" else "深度支持未确认"]
        parts.append('<div class="call warn">'+'　·　'.join(flags)+'</div>')
        parts.append(vis.blocks([("联合首位" if auto else "指定组织", x["tissue"]), ("TDR",num(x["tdr"])),
                       ("受影响 TPM",num(x["affected_tpm"])),("总 TPM",num(x["total_tpm"]))]))
        parts.append(f'<p>表达联合分 {num(x["score"])}　·　MoDs {num(x["mods"])}　·　{PATTERN[x["profile"]]}</p>'
                     f'<p>{tissue_line(x)}</p>')
        if x["matched_hpo"]:
            parts.append('<p>输入表型交集　'+e(x["matched_hpo"])+'</p>')
        if "gene_only" in reasons(x) and not x["cue_source"]:
            parts.append('<p class="muted">高分组织缺少对应疾病组映射，剂量机制仍待核实。</p>')
        parts.append('<p>建议核对表型　'+e(' · '.join(x["hpo_check"].split(';')[:5]) or '未提供其他 HPO')+'</p>')
        parts.append('<p class="muted">基因关联来源　'+e(x["source"])+'</p>')
        if related:
            parts.append(f'<details><summary>同一基因的其他关联与遗传方式（{len(related)} 条）</summary>')
            for y in related:
                parts.append(detail(y)+'<p class="muted">'+e(y["source"])+'</p>')
            parts.append('</details>')
        parts.append('<details><summary>55 个来源的表达量和 TDR 对照</summary>'+chart(profiles[k],x["tissue"])+'</details>'
                     '<footer><a href="#reverse">返回排序</a><span>科研探索 · 需独立复核</span></footer></article>')
    marked={gene_key(x):x["screen_flags"] for x in candidates if x.get("screen_flags")}
    counts=[sum(token in flags for flags in marked.values()) for token in ("common_supplement","retrocopy_","imprecise_no_sr_near_neutral_depth")]
    screen=('<p>补充审核标记了 '+str(len(marked))+' 个变异–基因对。外部常见记录 %d，疑似逆转录拷贝干扰 %d，断点不精确且深度接近正常 %d。类别可重叠。保留原始记录，暂停探索推荐。</p>'%tuple(counts) if marked else '')
    structures = {coord(x) for x in candidates if x["SVTYPE"] != "DEL"}
    parts.append('<article><h2>筛选范围及完整记录</h2>'+screen+'<p><a href="research_screen.tsv"><u>补充频率、假基因与断点审核表</u></a></p>'
                 f'<p>涉及编码基因的非缺失事件共 {len(structures)} 个，单独核查结构。重复需核对拷贝数、方向和插入位置，倒位及插入需核查断点。不会套用缺失 TDR 计分。</p>'
                 +structural_html(checks)+
                 '<p>入选要求受影响 TPM ≥ 1、TDR &gt; 0.25。MoDs 越低提示剂量越敏感，仅在表达联合分并列时辅助排序。缺失值保留为未评估。</p>'
                 '<p class="muted">关联库 '+e(case.get("knowledge",{}).get("version","未提供"))+' · '+VERSION+'</p>'
                 '<p><a href="research_top3.tsv"><u>科研探索表</u></a>　<a href="reverse_tissues.tsv"><u>组织谱</u></a>　'
                 '<a href="reverse_diseases.tsv"><u>完整疾病关联及未入选原因</u></a></p></article>')
    if case["sample_qc"] != "fail":
        seen = {gene_key(x) for x in selected}
        signals = []
        for x in sorted(candidates,key=lambda x:-(x["score"] or 0)):
            if (x.get("screen_flags") or gene_key(x) in seen or x["technical"]!="high_confidence"
                    or x["tdr"] is None or x["tdr"]<=.25 or x["affected_tpm"]<1):
                continue
            seen.add(gene_key(x))
            signals.append(x)
            if len(signals)==5:
                break
        if signals:
            group = ['<details><summary>其他高表达缺失 · 仅展示表达证据，不推荐疾病</summary>']
            for x in signals:
                group.append(f'<details><summary>{e(x["SYMBOL"])}　{e(event(x))}　{e(x["tissue"])} · '
                             f'TDR {num(x["tdr"])} · 受影响 TPM {num(x["affected_tpm"])}</summary>'
                             +chart(profiles[gene_key(x)],x["tissue"])+'</details>')
            parts[-1] = parts[-1].replace('</h2>', '</h2>'+''.join(group)+'</details>', 1)
    return ''.join(parts)


def structure_checks(candidates, genes, case):
    """No quantitative loss model for gains or breakpoint-only records."""
    wanted = {x["ENSG"] for x in candidates if x["SVTYPE"] in ("INV","INS","DUP")}
    if not wanted or case["sample_qc"] == "fail":
        return []
    loci = defaultdict(set)
    for g in genes:
        if g["ENSG"] in wanted:
            loci[g["ENSG"],g["CHROM"]].add((int(g["START"]),int(g["END"])))
    checks = []
    for x in candidates:
        if (x["SVTYPE"] not in ("DUP","INV","INS") or x["technical"] not in TECH
                or x["af_status"] not in ("low_AF","unresolved") or x["review"]
                or x["strength"] not in ("definitive","strong")
                or reasons(x)-SOFT-{"structure_only","mechanism_review","inheritance_mechanism_mismatch"}):
            continue
        bounds = loci[x["ENSG"],x["CHROM"]]
        if len(bounds)!=1:
            continue
        left,right = next(iter(bounds))
        start,end = int(x["START"]),int(x["END"])
        inside = left < start < right or (x["SVTYPE"]!="INS" and left < end < right)
        if x["SVTYPE"]=="DUP" and start<=left and end>=right:
            note = ("全基因重复，核实拷贝数及三倍剂量敏感机制。" if x["mechanism"]=="TS"
                    else "全基因重复，缺少匹配的三倍剂量敏感证据。")
        elif not inside:
            continue
        else:
            note = {"DUP":"部分重复，核查串联方向、插入位置和阅读框。",
                    "INV":"基因内倒位断点，复核双端连接及转录本影响。",
                    "INS":"基因内插入位点，复核插入序列和阅读框。"}[x["SVTYPE"]]
        x["structure_note"] = note
        checks.append(x)
    return sorted(checks,key=lambda x: (x["context"]!="disease_match",
                  not (x["SVTYPE"]=="DUP" and x["mechanism"]=="TS" and x["structure_note"].startswith("全基因")),
                  x["technical"]!="high_confidence", x["strength"]!="definitive",
                  event(x),x["SYMBOL"],x["disease_id"]))


def structural_html(checks):
    if not checks:
        return ""
    parts = ['<details><summary>独立结构复核 · 基因关联仅供核对，不计入 Top 3</summary>']
    seen = set()
    for x in checks:
        if gene_key(x) in seen or len(seen)>=5:
            continue
        seen.add(gene_key(x))
        parts.append(f'<h3>{e(x["SYMBOL"])}　{e(event(x))} · {e(x["gt"])}</h3>'
                     f'<p>{e(x["structure_note"])}　技术支持{TECH[x["technical"]]} · '
                     +('频率未定' if x["af_status"]=="unresolved" else '通过低频筛查')+'</p>'
                     f'<p>基因关联示例　{e(x["disease"])} · {e(x["disease_id"])} · {e(x["inheritance"])}'
                     f'　{e(x["inheritance_note"])}</p><p class="muted">{e(x["source"])}</p>')
    return ''.join(parts)+'<p>同一事件和基因仅展示一条例子，最多 5 对。全部提示见完整疾病关联表的 structure_note 列。</p></details>'
