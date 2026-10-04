"""Load the viral reference table shipped in ``Databases/``."""

import pandas as pd


class ReferenceCatalog:
    """Lookups from accession to the columns the summary and scaffolds use."""

    COLUMNS = [
        "code",
        "description",
        "family",
        "genus",
        "pubmed",
        "long",
        "host",
        "isolate",
        "country",
        "segment",
        "status",
        "gc",
        "seq",
    ]

    def __init__(self, table):
        code = table["code"].tolist()
        self.description = dict(zip(code, table["description"].tolist()))
        self.country = dict(zip(code, table["country"].tolist()))
        self.segment = dict(zip(code, table["segment"].tolist()))
        self.family = dict(zip(code, table["family"].tolist()))
        self.genus = dict(zip(code, table["genus"].tolist()))
        self.pubmed = dict(zip(code, table["pubmed"].tolist()))
        self.length = dict(zip(code, table["long"].tolist()))
        self.host = dict(zip(code, table["host"].tolist()))
        self.sequence = dict(zip(code, table["seq"].tolist()))

    @classmethod
    def load(cls, path):
        table = pd.read_csv(path, delimiter="\t", names=cls.COLUMNS)
        return cls(table)
