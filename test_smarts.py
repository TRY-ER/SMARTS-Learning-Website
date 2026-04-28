from rdkit import Chem

print("Testing RDKit recursive SMARTS capabilities")
print("=" * 50)

# Test patterns
test_patterns = [
    "[#6]",                           # Simple carbon
    "[#6]=[O]",                       # Carbonyl group
    "[#6;$([#6]=[O])]",              # Carbon bonded to carbonyl carbon (recursive)
    "[#6;!$([#6](=O))]",             # Carbon NOT bonded to carbonyl carbon (recursive)
]

print("Pattern parsing:")
for pattern in test_patterns:
    mol = Chem.MolFromSmarts(pattern)
    status = "PASS" if mol else "FAIL"
    print(f"  {pattern:<30} -> {status}")

print()
print("Testing with acetone (CC(=O)C):")
acetone = Chem.MolFromSmiles("CC(=O)C")
if acetone:
    for pattern in test_patterns:
        pattern_mol = Chem.MolFromSmarts(pattern)
        if pattern_mol:
            matches = acetone.GetSubstructMatches(pattern_mol)
            print(f"  {pattern:<30} -> {len(matches)} matches")
            if matches:
                print(f"    Matched atom indices: {matches[0] if matches else 'None'}")
        else:
            print(f"  {pattern:<30} -> FAILED TO PARSE")
else:
    print("Failed to parse acetone")

print()
print("Testing with acetamide (CC(=O)NC):")
acetamide = Chem.MolFromSmiles("CC(=O)NC")
if acetamide:
    for pattern in test_patterns:
        pattern_mol = Chem.MolFromSmarts(pattern)
        if pattern_mol:
            matches = acetamide.GetSubstructMatches(pattern_mol)
            print(f"  {pattern:<30} -> {len(matches)} matches")
            if matches:
                print(f"    Matched atom indices: {matches[0] if matches else 'None'}")
        else:
            print(f"  {pattern:<30} -> FAILED TO PARSE")
else:
    print("Failed to parse acetamide")
