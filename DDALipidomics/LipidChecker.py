"""Launch the shared LipidChecker with DDA retention-time matching."""

if __name__ == "__main__" and not __package__:
    from pathlib import Path
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from PublicScripts.DDALipidomics.DDA_Matching import match_accepted_lipids
from PublicScripts.Lipids.LipidChecker import main


if __name__ == "__main__":
    main(match_lipids=match_accepted_lipids)
