"""Mutation tests on an existing certificate, with no input to the design."""

import json
from paths import BASE, verify


def check(label, change, where):
    entry = json.loads((BASE / "paths.json").read_text())[-1]
    change(entry)
    try:
        verify(entry)
    except ArithmeticError as error:
        if str(error) != where:
            raise
        print(label, "rejected", error)
        return
    raise RuntimeError(label)


if __name__ == "__main__":
    check("fake cube", lambda c: c.update(start=1), "geometry")
    check("uncovered period three", lambda c: c["coverage"].pop(0), "bracket")
    check("no growth", lambda c: c["path"][0].__setitem__(0, 3), "growth")
    check("false input margin", lambda c: c.update(cap="0.04"), "incoming")
    check("zero cost", lambda c: c["path"][0].__setitem__(3, "1e-80"), "outgoing")
    check("excessive gap", lambda c: c.update(gap="20"), "tail")
