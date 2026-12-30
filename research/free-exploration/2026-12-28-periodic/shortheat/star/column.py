"""Use the two orbit cuts and restrict the pair estimate to phi-perp."""

import sys
from table import HERE, NEUTRAL, need

if __name__ == "__main__":
    from neutral import refine

    need(list(NEUTRAL) == [18, 19, 20], "jobs")
    sys.argv.extend(
        ["--discount", str(HERE / "discount.gz"), "--credits", str(HERE / "column.gz")]
    )
    refine.main()
