import struct
import zlib
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
GENES = ROOT / "data" / "genes"
RESULTS = ROOT / "results"


def extract_bigbed(path: Path) -> pd.DataFrame:
    data = path.read_bytes()
    magic, _, _, _, full_data_offset, full_index_offset = struct.unpack_from("<IHHQQQ", data, 0)
    if magic != 0x8789F2EB:
        raise ValueError(f"{path.name} 不是 BigBed 文件")

    rows = []
    cursor = full_data_offset
    while cursor < full_index_offset:
        marker = data.find(b"\x78\x9c", cursor, full_index_offset)
        if marker < 0:
            break
        decompressor = zlib.decompressobj()
        raw = decompressor.decompress(data[marker:full_index_offset])
        if not decompressor.eof:
            raise ValueError(f"{path.name} 的压缩块未正常结束")
        position = 0
        while position + 12 <= len(raw):
            chrom_id, chrom_start, chrom_end = struct.unpack_from("<III", raw, position)
            position += 12
            stop = raw.find(b"\x00", position)
            if stop < 0:
                raise ValueError(f"{path.name} 的名称字段缺少终止符")
            gene = raw[position:stop].decode("ascii", errors="strict")
            position = stop + 1
            if gene:
                rows.append(
                    {
                        "gene": gene.upper(),
                        "chrom_id": chrom_id,
                        "chrom_start": chrom_start,
                        "chrom_end": chrom_end,
                    }
                )
        consumed = len(data[marker:full_index_offset]) - len(decompressor.unused_data)
        cursor = marker + consumed
    return pd.DataFrame(rows).drop_duplicates()


for database in ["CellAge", "GenAge"]:
    frame = extract_bigbed(GENES / f"{database}.bb")
    frame.sort_values(["gene", "chrom_id", "chrom_start"]).to_csv(
        RESULTS / f"{database.lower()}_genes.csv",
        index=False,
        encoding="utf-8-sig",
    )
    print(f"{database}: {frame['gene'].nunique()} 个基因，{len(frame)} 条注释")
