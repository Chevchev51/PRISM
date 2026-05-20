from dataclasses import dataclass
from enum import Enum

import sqlite3



# ---------- ENUMS ----------

class PartType(Enum):
    promoter = "promoter"
    rbs = "rbs"
    cds = "CDS"
    terminator = "terminator"
    site = "primer bind"
    misc_site = "misc feature"
    ltr = "LTR"


class Direction(Enum):
    forward = 1
    reverse = -1


# ---------- DATA STRUCTURES ----------

@dataclass
class Part:
    ptype: PartType
    sequence: str
    startPos: int
    endPos: int
    dir: Direction
    strength: float

@dataclass
class Methyl_site:
    seq: str
    methyled_pos: int

@dataclass
class Host:
    restriction_sites: list[str] 
    methylation_sites: list[Methyl_site]
@dataclass
class Plasmid:
    id: int
    sequence: str
    length: int
    parts: list[Part]
    host: Host



# ---------- 1. data correctness ----------
def has_all_required_types(pl: Plasmid) -> bool:
    types = {p.ptype for p in pl.parts}
    return (
        #PartType.rbs in types and
        #PartType.terminator in types and
        PartType.promoter in types and
        PartType.cds in types
    )

def valid_part_pos(pl: Plasmid, p: Part) -> bool:
    return (
        0 <= p.startPos < pl.length and
        0 <= p.endPos < pl.length
    )

def valid_all_parts_pos(pl: Plasmid) -> bool:
    return all(valid_part_pos(pl, p) for p in pl.parts)

# ---------- 2. order ----------

def valid_next(a: Part, b: Part) -> bool:
    allowed = {
        (PartType.promoter, PartType.promoter),
        (PartType.promoter, PartType.rbs),
        (PartType.rbs, PartType.rbs),
        (PartType.rbs, PartType.cds),
        (PartType.cds, PartType.cds),
        (PartType.cds, PartType.terminator),
        (PartType.cds, PartType.promoter),
        (PartType.cds, PartType.cds),
        (PartType.terminator, PartType.terminator),
        (PartType.terminator, PartType.promoter),
    }
    return (a.ptype, b.ptype) in allowed

def valid_circular_order(parts: list[Part]) -> bool:
    if len(parts) <= 1:
        return True

    for i in range(len(parts)):
        a = parts[i]
        b = parts[(i + 1) % len(parts)]
        if not valid_next(a, b):
            return False

    return True

order_parts_list = [PartType.promoter, PartType.cds, PartType.rbs, PartType.terminator]
def valid_fwd_rev_order(pl: Plasmid) -> bool:

    forward = sorted(
        [p for p in pl.parts if p.dir == Direction.forward and p.ptype in order_parts_list],
        key=lambda p: p.startPos
    )

    reverse = sorted(
        [p for p in pl.parts if p.dir == Direction.reverse and p.ptype in order_parts_list],
        key=lambda p: p.startPos
    )

    return valid_circular_order(forward) and valid_circular_order(reverse)

# ---------- 3. overlap ----------

def to_segments(p: Part, L: int):
    if p.startPos <= p.endPos:
        return [(p.startPos, p.endPos)]
    else:
        # Split the wrap: (Start to End of Plasmid) and (Start of Plasmid to End)
        return [(p.startPos, L), (0, p.endPos)]
    
def calculate_interference_penalty(part_a, part_b, overlap_len: int) -> float:
    if overlap_len <= 0:
        return 1.0
    
    # Mode 1: Head-to-Head (Opposite Directions)
    if part_a.dir != part_b.dir:
        k = 0.1
        
    # Mode 2: One part is a Promoter being "run over" by a CDS
    elif part_a.ptype == PartType.promoter or part_b.ptype == PartType.promoter:
        k = 0.05
        
    # Mode 3: Tandem parts (Same Direction)
    else:
        k = 0.01
        
    return math.exp(0.05*-k * overlap_len)

def overlap_len(a: Part, b: Part, L: int) -> int:
    total = 0
    for a1, a2 in to_segments(a, L):
        for b1, b2 in to_segments(b, L):
            start = max(a1, b1)
            stop = min(a2, b2)
            if start < stop:
                total += (stop - start)
    return total

# penalty
def overlap_penalty(a: Part, b: Part, L: int) -> int:
    overlap_length = overlap_len(a, b, L)
    penalty = calculate_interference_penalty(a, b, overlap_length)
    if a.dir == b.dir:
        return penalty
    else:
        return penalty * penalty
    
# total score
def total_overlap_score(pl: Plasmid) -> float:
    total = 1.0
    parts = pl.parts

    for i in range(len(parts)):
        for j in range(i + 1, len(parts)):
            total = total * overlap_penalty(parts[i], parts[j], pl.length)

    return total


# ---------- 4. calculating burden ---------------
def calculate_load(pl: Plasmid, copy_number: int) -> float:
    total_expression_drain = 0.0
    
    # We track strengths for both strands separately
    # index 0 = reverse (-1), index 1 = forward (1)
    current_p = {Direction.forward: 0.0, Direction.reverse: 0.0}
    current_r = {Direction.forward: 0.0, Direction.reverse: 0.0}

    for part in pl.parts:
        d = part.dir  # Direction of the current part
        
        if part.ptype == PartType.promoter:
            # Cumulative strength for tandem promoters
            current_p[d] += getattr(part, 'strength', 1.0)
            
        elif part.ptype == PartType.rbs:
            # RBS strength (usually doesn't stack, just replaces)
            current_r[d] = getattr(part, 'strength', 1.0)
            
        elif part.ptype == PartType.cds:
            # Calculate load using the strengths on the SAME strand
            p_val = current_p[d]
            r_val = current_r[d]
            
            # Avoid math errors if strengths are 0
            if p_val > 0 and r_val > 0:
                amino_acids = len(part.sequence) / 3
                load = copy_number * (p_val * r_val * amino_acids)
                total_expression_drain += load
            
            # Reset RBS after CDS (standard for non-overlapping genes)
            current_r[d] = 0.0
            
        elif part.ptype == PartType.terminator:
            # A terminator kills the "cumulative" promoter strength on that strand
            current_p[d] = 0.0

    return total_expression_drain

def calculate_multiplier (load : float):
    # This represents the total "Load Units" an E. coli cell can handle
    # based on CopyNumber * P * R * AA_Length
    Ecoli_normal_expression = 100_000_000
    growth_rate_multiplier =  1/(1+(load/Ecoli_normal_expression))
    return growth_rate_multiplier
import math
def calculate_final_burden_multiplier(P: Plasmid) -> float:
    base_multiplier = calculate_multiplier(calculate_load(P, 500))
    hours = 3.0
    # E. coli doubles roughly every 20 mins -> 3 generations per hour
    generations = hours * 3 
    
    # The competitive success probability
    success_prob = math.pow(base_multiplier, generations)
    return success_prob

# ---------- 5. restriction site --------------
def is_subseq (sequence: str, site: str):
    rev_circular_seq = sequence[::-1]  #considered reverse
    return (site in sequence) or (site in rev_circular_seq)

def is_site_blocked(plasmid_seq: str, res_start: int, res_len: int, host: Host) -> bool:
    L = len(plasmid_seq)
    for Msite in host.methylation_sites:
        pos = Msite.methyled_pos
        window_start = res_start - pos
        window_len = len(Msite.seq) - 1
        window_end = window_start + window_len
        if (window_end < L):
            window = plasmid_seq[window_start: window_end]
        else:   #handle circular
            window = plasmid_seq[window_start: L] + plasmid_seq[:window_end - L]
        if(is_subseq(window, Msite.seq)):
            return True
    return False # SAFE
        
def find_active_landmines(plasmid: Plasmid):
    active_sites = []
    seq = plasmid.sequence
    rc_seq = seq[:-1] # The other strand
    L = len(seq)
    
    for res_site in plasmid.host.restriction_sites:
        # We check BOTH strands for the landmine
        for current_strand in [seq, rc_seq]:
            search_seq = current_strand + current_strand[:len(res_site)-1]
            start = 0
            while True:
                idx = search_seq.find(res_site, start)
                if idx == -1 or idx >= L: break
                
                # Check if this specific instance is blocked
                if not is_site_blocked(current_strand, idx, len(res_site), plasmid.host):
                    active_sites.append({"site": res_site, "pos": idx})
                start = idx + 1
    return active_sites

def has_no_cutted_site(pl:Plasmid):
    return find_active_landmines(pl) == []

# ---------- final validity and score ----------
def is_valid(pl: Plasmid) -> bool:
    return (
        pl.length == len(pl.sequence) and
        valid_all_parts_pos(pl) and
        has_all_required_types(pl) and
        #valid_fwd_rev_order(pl) and
        has_no_cutted_site(pl)
    )

def score(pl: Plasmid) -> int:
    if not is_valid(pl):
        return 0
    #magic num
    return 100 * total_overlap_score(pl) * calculate_final_burden_multiplier(pl)

def extract_features(pl: Plasmid):
    # We turn your boolean checks into 1s and 0s (Evidence)
    return {
        "has_types": 1 if has_all_required_types(pl) else 0,
        "valid_pos": 1 if valid_all_parts_pos(pl) else 0,
        "valid_order": 1 if valid_fwd_rev_order(pl) else 0,
        "overlap_penalty": total_overlap_score(pl) # Continuous evidence
    }
# --------- Main --------------
#there should be a big list of host -> enzyme list

#test methyl
Dam = "GATC"
Dcm = "CCWGG"
#test restriction enzyme
EcoRI = "GAATTC"
BamHI = "GGATCC"
HindIII = "AAGCTT"
BsaI = "GGTCTC" #	1 / 5 bp away
BsmBI = "CGTCTC" #	1 / 5 bp away
BbsI = "GAAGAC" #	2 / 6 bp away
SapI = "GCTCTTC" #	1 / 4 bp away

def create_lab_ecoli_host() -> Host:
    return Host(
        restriction_sites=[
        ],  # NOTHING cuts
        methylation_sites=[
            Methyl_site("GATC", 1),   # Dam
            Methyl_site("CCWGG", 2),  # Dcm (W = A/T, you may simplify)
        ]
    )
def parse_part_type(t: str) -> PartType:
    t = t.lower()
    if "promoter" in t:
        return PartType.promoter
    if "rbs" in t:
        return PartType.rbs
    if "cds" in t:
        return PartType.cds
    if "terminator" in t:
        return PartType.terminator
    raise ValueError(t)

def parse_direction(d: int) -> Direction:
    return Direction.forward if d == 1 else Direction.reverse

def get_strength(f : str):
    if "bla" in f:
        return 0.25
    return 1.0
def load_plasmids(db_path: str):
    conn = sqlite3.connect(db_path)
    cur = conn.cursor()

    plasmid_rows = cur.execute(
        "SELECT id, sequence, length FROM Plasmid"
    ).fetchall()

    plasmids = []

    for pid, sequence, length in plasmid_rows:
        part_rows = cur.execute(
            "SELECT type, sequence, start, end, direction, function FROM Part WHERE corresponding_plasmid=?",
            (pid,)
        ).fetchall()

        parts = []
        ecoli = create_lab_ecoli_host()

        for t, seq, start, end, d, function in part_rows:
            try:
                parts.append(
                    Part(
                        parse_part_type(t),
                        seq,
                        start,
                        end,
                        parse_direction(d),
                        get_strength(function)
                    )
                )
            except:
                continue
        
        plasmids.append(
            Plasmid(pid, sequence, length, parts, ecoli)
        )

    return plasmids

def debug_plasmid(pl):
    print("length check:", pl.length == len(pl.sequence))
    print("valid positions:", valid_all_parts_pos(pl))
    print("has required parts:", has_all_required_types(pl))
    #print("valid order:", valid_fwd_rev_order(pl))
    print("has overlap score:", total_overlap_score(pl))
    print("has burden multiplier:", calculate_final_burden_multiplier(pl))
    print("has no cutted site: ", has_no_cutted_site(pl))
    print(find_active_landmines(pl))

def evaluate_database(db_path: str):
    plasmids = load_plasmids(db_path)

    results = []

    for pl in plasmids:
        s = score(pl)
        print(f"Plasmid ID: {pl.id}, Score: {s}")
        debug_plasmid(pl)
        results.append((pl.id, s))
    return results


# ---- Main.2 past generate simulated data -----


DNA_BASES = ["A", "T", "C", "G"]


def random_sequence(length: int) -> str:
    return "".join(random.choice(DNA_BASES) for _ in range(length))

import random
def generate_valid_plasmid(pid: int) -> Plasmid:
    length = random.randint(800, 2000)
    sequence = random_sequence(length)

    spacing = length // 6
    size = 50

    parts = [
        Part(PartType.promoter, random_sequence(size), 0, size, Direction.forward, 1.0),
        Part(PartType.rbs, random_sequence(size), spacing, spacing + size, Direction.forward, 1.0),
        Part(PartType.cds, random_sequence(size), 2 * spacing, 2 * spacing + size, Direction.forward, 1.0),
        Part(PartType.terminator, random_sequence(size), 3 * spacing, 3 * spacing + size, Direction.forward, 1.0),
    ]

    return Plasmid(pid, sequence, length, parts, create_lab_ecoli_host())
#invalid
def invalid_wrong_order(pid: int) -> Plasmid:
    length = random.randint(800, 2000)
    sequence = random_sequence(length)

    size = 50

    parts = [
        Part(PartType.cds, random_sequence(size), 0, size, Direction.forward, 1.0),
        Part(PartType.promoter, random_sequence(size), 200, 250, Direction.forward, 1.0),
        Part(PartType.rbs, random_sequence(size), 400, 450, Direction.forward, 1.0),
        Part(PartType.terminator, random_sequence(size), 600, 650, Direction.forward, 1.0),
    ]

    return Plasmid(pid, sequence, length, parts)

def invalid_overlap(pid: int) -> Plasmid:
    length = random.randint(800, 2000)
    sequence = random_sequence(length)

    parts = [
        Part(PartType.promoter, random_sequence(80), 100, 300, Direction.forward),
        Part(PartType.rbs, random_sequence(80), 250, 400, Direction.forward),  # overlap
        Part(PartType.cds, random_sequence(80), 500, 600, Direction.forward),
        Part(PartType.terminator, random_sequence(80), 700, 800, Direction.forward),
    ]

    return Plasmid(pid, sequence, length, parts)

def invalid_direction(pid: int) -> Plasmid:
    length = random.randint(800, 2000)
    sequence = random_sequence(length)

    size = 50

    parts = [
        Part(PartType.promoter, random_sequence(size), 0, size, Direction.forward),
        Part(PartType.rbs, random_sequence(size), 200, 250, Direction.reverse),  # wrong direction
        Part(PartType.cds, random_sequence(size), 400, 450, Direction.forward),
        Part(PartType.terminator, random_sequence(size), 600, 650, Direction.forward),
    ]

    return Plasmid(pid, sequence, length, parts)
def generate_dataset():
    plasmids = []

    # 50 VALID
    for i in range(50):
        plasmids.append(generate_valid_plasmid(i))

    # 50 INVALID (balanced types)
    for i in range(50, 100):
        mode = random.choice(["order", "overlap", "direction"])

        if mode == "order":
            plasmids.append(invalid_wrong_order(i))
        elif mode == "overlap":
            plasmids.append(invalid_overlap(i))
        else:
            plasmids.append(invalid_direction(i))

    return plasmids

def test_generated_data():
    plasmids = generate_dataset()

    for pl in plasmids:
        s = score(pl)
        print(f"Plasmid {pl.id}: score = {s}")
        debug_plasmid(pl)

# ------- Main.3 current generate plasmid ------
def generate_parts_dictionary(plasmids : list):
    parts = []
    for plasmid in plasmids:
        for part in plasmid.parts:
            parts.append(part)
    return parts

from collections import defaultdict

def create_distribution_pool(parts: list[Part]):
    pool = defaultdict(list)

    for p in parts:
        pool[p.ptype].append(p)

    return pool

import random
#main 3.1 valid plasmid
def sample_part(pool, ptype):
    return random.choice(pool[ptype])

def sample_plasmid(pool, pid):
    length = random.randint(800, 2000)
    sequence = random_sequence(length)

    spacing = length // 6

    parts = [
        sample_part(pool, PartType.promoter),
        #sample_part(pool, PartType.rbs),
        sample_part(pool, PartType.cds),
        #sample_part(pool, PartType.terminator),
    ]

    # IMPORTANT: reset positions (don’t reuse original!)
    new_parts = []
    for i, p in enumerate(parts):
        start = i * spacing
        end = start + len(p.sequence)

        new_parts.append(
            Part(p.ptype, p.sequence, start, end, p.dir, p.strength)
        )

    return Plasmid(pid, sequence, length, new_parts, create_lab_ecoli_host())

#main 3.2  fully random plasmid
def random_part(L: int) -> Part:
    ptype = random.choice(list(PartType))
    
    part_len = random.randint(30, 300)
    start = random.randint(0, L - 1)
    end = (start + part_len) % L  # allow circular wrap
    
    direction = random.choice([Direction.forward, Direction.reverse])
    
    strength = random.uniform(0.1, 2.0)  # completely random
    
    return Part(
        ptype,
        random_sequence(part_len),
        start,
        end,
        direction,
        strength
    )
def generate_random_plasmid(pid: int) -> Plasmid:
    length = random.randint(500, 5000)
    sequence = random_sequence(length)

    num_parts = random.randint(1, 20)  # arbitrary

    parts = [random_part(length) for _ in range(num_parts)]

    return Plasmid(
        pid,
        sequence,
        length,
        parts,
        create_lab_ecoli_host()
    )

#main 3.3 random plasmid but parts are from pool
def random_part_from_pool(pool, L: int) -> Part:
    # pick a random type first
    ptype = random.choice(list(pool.keys()))
    
    # pick a real part of that type
    template = random.choice(pool[ptype])
    
    part_len = len(template.sequence)
    
    start = random.randint(0, L - 1)
    end = (start + part_len) % L  # allow circular
    
    direction = random.choice([Direction.forward, Direction.reverse])
    
    return Part(
        ptype,
        template.sequence,   # real biological sequence
        start,
        end,
        direction,
        template.strength    # reuse real strength
    )
def assemble_sequence_from_parts(parts, L):
    seq = ["A"] * L  # placeholder

    for p in parts:
        segs = to_segments(p, L)
        for start, end in segs:
            for i in range(start, end):
                seq[i] = p.sequence[(i - start) % len(p.sequence)]

    return "".join(seq)
def generate_random_plasmid_from_pool(pid: int, pool) -> Plasmid:
    length = random.randint(800, 5000)

    num_parts = random.randint(1, 20)

    parts = [random_part_from_pool(pool, length) for _ in range(num_parts)]

    sequence = assemble_sequence_from_parts(parts, length)

    return Plasmid(
        pid,
        sequence,
        length,
        parts,
        create_lab_ecoli_host()
    )
# ------- Main.4 plot ------
import matplotlib.pyplot as plt
import matplotlib.pyplot as plt

def plot_score_distribution(results, name : str):
    scores = [s for (_, s) in results]

    plt.figure()
    plt.hist(scores, bins=20)
    plt.xlabel("Score")
    plt.ylabel("Number of Plasmids")
    plt.title(name)

    plt.show()

def plot_scores(results):
    ids = [pid for (pid, _) in results]
    scores = [s for (_, s) in results]

    plt.figure()
    plt.scatter(ids, scores)
    plt.xlabel("Plasmid ID")
    plt.ylabel("Score")
    plt.title("Plasmid Scores")

    plt.show()

def plot_valid_vs_invalid(results, separate_point : int):
    valid_scores = [s for (pid, s) in results if pid < separate_point]
    invalid_scores = [s for (pid, s) in results if pid >= separate_point]

    plt.figure()
    # Force the bins to go from 0 to 100 specifically
    plt.hist(valid_scores, bins=[0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75, 80, 85, 90, 95, 100], alpha=0.5, label="Valid")
    plt.hist(invalid_scores, bins=[0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75, 80, 85, 90, 95, 100], alpha=0.5, label="Invalid")
    
    plt.xlabel("Score")
    plt.ylabel("Count")
    plt.title("Valid vs Invalid Plasmid Scores")
    plt.legend()

    plt.show()

def plot_valid_vs_invalid2(valid_scores, invalid_scores, separate_point : int):
    valid_scores = [s for (pid, s) in valid_scores]
    random_scores = [s for (pid, s) in invalid_scores]
    plt.figure()
    # Force the bins to go from 0 to 100 specifically
    plt.hist(valid_scores, bins=[0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75, 80, 85, 90, 95, 100], alpha=0.5, label="Valid")
    plt.hist(random_scores, bins=[0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75, 80, 85, 90, 95, 100], alpha=0.5, label="Random")
    
    plt.xlabel("Score")
    plt.ylabel("Count")
    plt.title("Valid vs Random Plasmid Scores")
    plt.legend()

    plt.show()
#4.1 tagged plot
def get_failure_reasons(pl: Plasmid):
    reasons = []

    if not (pl.length == len(pl.sequence)):
        reasons.append("length_mismatch")

    if not valid_all_parts_pos(pl):
        reasons.append("invalid_position")

    if not has_all_required_types(pl):
        reasons.append("missing_required_types")

    if not has_no_cutted_site(pl):
        reasons.append("restriction_site")

    # optional (currently disabled in is_valid)
    if not valid_fwd_rev_order(pl):
        reasons.append("invalid_order")

    # if nothing failed → valid
    if len(reasons) == 0:
        reasons.append("valid")

    return reasons
from collections import Counter

def analyze_failure_modes(plasmids):
    counter = Counter()

    for pl in plasmids:
        reasons = get_failure_reasons(pl)
        for r in reasons:
            counter[r] += 1

    return counter
def plot_failure_modes(plasmids, name : str):
    counter = analyze_failure_modes(plasmids)

    labels = list(counter.keys())
    values = list(counter.values())

    plt.figure()
    plt.bar(labels, values)

    plt.xlabel("Failure Reason")
    plt.ylabel("Count")
    plt.title(name)

    plt.xticks(rotation=30)
    plt.show()
def main():
    #evaluate_database("C:/Users/86132/Desktop/gene_database.db")
    #test_generated_data()
    

    #results = [(pl.id, score(pl)) for pl in plasmids]
    results = evaluate_database("C:/Users/86132/Desktop/gene_database.db")
    plot_score_distribution(results, "Score distribution of 91 real-world plasmid")

    #generate pool
    plasmids = load_plasmids("C:/Users/86132/Desktop/gene_database.db")
    dict = generate_parts_dictionary(plasmids)
    pool = create_distribution_pool(dict)
    #from pool
    random_plasmids_from_pool = [generate_random_plasmid_from_pool(i, pool) for i in range(1000)]
    results0 = [(pl.id, score(pl)) for pl in random_plasmids_from_pool]
    plot_failure_modes(random_plasmids_from_pool, "Fail mode distribution")
    plot_score_distribution(results0, "Score of plasmid in distribution pool")
    
    plot_valid_vs_invalid2(results[3:53], results0[:50], 50)
    
    #design_valid
    valid_plasmids = [sample_plasmid(pool, i) for i in range(100)]
    results1 = [(pl.id, score(pl)) for pl in valid_plasmids]
    plot_score_distribution(results1, "Score of simulated valid plasmids")
    #random_plasmids = [generate_random_plasmid(i) for i in range(100)]
    #results = [(pl.id, score(pl)) for pl in random_plasmids]
    #plot_score_distribution(results)
    #plot_valid_vs_invalid(results2)
    #print(results)
    
    import pyro


    # A quick 'health check' to ensure Pyro can talk to the Torch backend
    #dist = pyro.distributions.Normal(0, 1)
    #print(f"Sample:  {dist.sample()}")
    

if __name__ == "__main__":
    main()
