"""Helper for editing supp_recipes.py during development: insert replacement tuples before the end marker of a recipe list."""
import sys, re
def add(part_end_marker, text, p="supp_recipes.py"):
    s = open(p).read()
    assert s.count(part_end_marker) == 1, part_end_marker
    s = s.replace(part_end_marker, text + part_end_marker)
    open(p, "w").write(s)
