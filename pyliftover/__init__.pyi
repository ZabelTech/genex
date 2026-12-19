"""Local chain-file API used by Genoscope, checked against pyliftover 0.4.1."""

class LiftOver:
    def __init__(self, from_db: str) -> None: ...
    def convert_coordinate(
        self, chromosome: str, position: int, strand: str = "+",
    ) -> list[tuple[str, int, str, int]] | None: ...
