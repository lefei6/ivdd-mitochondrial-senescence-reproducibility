import struct
import zlib
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data" / "genes" / "CellAge.bb"
OUTPUT = ROOT / "results" / "cellage_genes.csv"


data = INPUT.read_bytes()
magic, version, zoom_levels, chrom_tree_offset, full_data_offset, full_index_offset = (
    struct.unpack_from("<IHHQQQ", data, 0)
)
if magic != 0x8789F2EB:
    raise ValueError(f"不是 BigBed 文件：{magic:08X}")

names = []
blocks = []
cursor = full_data_offset
while cursor < full_index_offset:
    marker = data.find(b"\x78\x9c", cursor, full_index_offset)
    if marker < 0:
        break
    decompressor = zlib.decompressobj()
    raw = decompressor.decompress(data[marker:full_index_offset])
    if not decompressor.eof:
        raise ValueError(f"偏移 {marker} 的压缩块没有正常结束")
    blocks.append((marker, len(raw)))
    pos = 0
    while pos + 12 <= len(raw):
        chrom_id, chrom_start, chrom_end = struct.unpack_from("<III", raw, pos)
        pos += 12
        end = raw.find(b"\x00", pos)
        if end < 0:
            raise ValueError("BigBed 名称字段缺少终止符")
        name = raw[pos:end].decode("ascii", errors="strict")
        pos = end + 1
        if name:
            names.append(
                {
                    "gene": name,
                    "chrom_id": chrom_id,
                    "chrom_start": chrom_start,
                    "chrom_end": chrom_end,
                }
            )
    cursor = marker + max(1, len(data[marker:full_index_offset]) - len(decompressor.unused_data))

genes = (
    pd.DataFrame(names)
    .drop_duplicates()
    .sort_values(["gene", "chrom_id", "chrom_start"])
    .reset_index(drop=True)
)
OUTPUT.parent.mkdir(parents=True, exist_ok=True)
genes.to_csv(OUTPUT, index=False, encoding="utf-8-sig")

print(f"BigBed 版本：{version}")
print(f"压缩块：{blocks}")
print(f"条目数：{len(names)}")
print(f"唯一基因数：{genes['gene'].nunique()}")
print(f"输出：{OUTPUT}")
print(genes["gene"].head(20).to_string(index=False))
