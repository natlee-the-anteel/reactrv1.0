"""Small deterministic helpers for GFF3 preprocessing."""


def sort_gff3_lines(lines):
    """Sort GFF3 feature rows by coordinate with parent-first tie breaking.

    Valid feature rows sort by seqid, start, feature priority, descending
    span, end, and full row text. Non-feature/malformed rows are retained
    after valid rows in lexical order, making output deterministic.
    """
    def key(line):
        row = line.rstrip("\r\n")
        fields = row.split("\t")
        if len(fields) < 9:
            return (1, row)
        try:
            start = int(fields[3])
            end = int(fields[4])
        except ValueError:
            return (1, row)

        feature_type = fields[2]
        priority = {"gene": 0, "mRNA": 1}.get(feature_type, 2)
        return (
            0,
            fields[0],
            start,
            priority,
            -(end - start),
            end,
            row,
        )

    return sorted(lines, key=key)
