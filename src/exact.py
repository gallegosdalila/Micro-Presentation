
def exact_jaccard(a: set, b: set) -> float:
    """Set Jaccard: shared k-mers over total distinct k-mers. 
    Empty set defined as 0.0"""
    # " & " can be used directly to define intersections in sets 
    intersection = a & b # k-mers present in BOTH proteins

    # in Python, you can directly use " | " for union on the sets
    union = a | b # k-mers present in either protein

    if not union:
        return 0.0
    return len(intersection) / len(union)

def containment(a: set, b: set) -> float:
    """Fraction of a's k-mers that appear in b. Asymmetric."""
    if not a:
        return 0.0
    return len(a & b) / len(a) # shared k-mers as a fraction of a's total


 
