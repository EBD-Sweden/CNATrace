use crate::io::BinStatus;
use std::collections::HashMap;
use std::fs::File;
use std::io::{Cursor, Read, Seek, SeekFrom};

use anyhow::{bail, Context, Result};
#[cfg(test)]
use byteorder::WriteBytesExt;
use byteorder::{LittleEndian, ReadBytesExt};
use flate2::read::ZlibDecoder;
#[cfg(test)]
use std::io::Write;

use crate::io::BinCount;

#[derive(Debug, Clone)]
struct Chromosome {
    index: i32,
    name: String,
    length: u64,
}

#[derive(Debug)]
struct HicHeader {
    version: i32,
    master_index: u64,
    chromosomes: Vec<Chromosome>,
    resolutions: Vec<u32>,
}

#[derive(Debug)]
struct BlockEntry {
    filepos: u64,
    size: u32,
}

#[derive(Debug)]
struct ContactRecord {
    bin_x: usize,
    bin_y: usize,
    count: f64,
}

pub fn read_hic_counts(path: &str, target_bin_size: u64) -> Result<Vec<BinCount>> {
    anyhow::ensure!(target_bin_size > 0, "bin_size must be > 0");

    let mut file = File::open(path).with_context(|| format!("failed to open .hic file: {path}"))?;
    let header = read_header(&mut file)?;
    let resolution = pick_closest_resolution(&header.resolutions, target_bin_size as u32)?;
    eprintln!("[hic] Using resolution {resolution}bp");

    let pair_offsets = read_pair_offsets(&mut file, header.master_index)?;

    let mut out = Vec::new();
    for chrom in header
        .chromosomes
        .iter()
        .filter(|chrom| !chrom.name.eq_ignore_ascii_case("all"))
    {
        let n_bins = chrom.length.div_ceil(resolution as u64) as usize;
        let mut marginals = vec![0.0_f64; n_bins];
        let key = format!("{}_{}", chrom.index, chrom.index);

        if let Some(&pair_pos) = pair_offsets.get(&key) {
            let blocks = read_block_directory(&mut file, pair_pos, "BP", resolution as i32)?;
            for block in blocks {
                for record in read_block(&mut file, header.version, &block)? {
                    if record.bin_x >= n_bins || record.bin_y >= n_bins {
                        continue;
                    }
                    marginals[record.bin_x] += record.count;
                    if record.bin_x != record.bin_y {
                        marginals[record.bin_y] += record.count;
                    }
                }
            }
        }

        for (i, count) in marginals.into_iter().enumerate() {
            let start = (i as u64) * resolution as u64;
            let end = (start + resolution as u64).min(chrom.length);
            out.push(BinCount {
                chrom: chrom.name.clone(),
                start,
                end,
                count: count.max(0.0).round() as u64,
                gc: 0.0,
                status: BinStatus::Ok,
            });
        }
    }

    Ok(out)
}

fn read_header(file: &mut File) -> Result<HicHeader> {
    let mut magic = [0u8; 3];
    file.read_exact(&mut magic)?;
    let _nul = file.read_u8()?;
    if &magic != b"HIC" {
        bail!("This does not appear to be a .hic file (bad magic)");
    }

    let version = file.read_i32::<LittleEndian>()?;
    let master_raw = file.read_i64::<LittleEndian>()?;
    anyhow::ensure!(
        master_raw >= 0,
        "corrupt .hic: negative master index offset"
    );
    let master_index = master_raw as u64;
    let _genome = read_cstring(file)?;

    let n_attributes = file.read_i32::<LittleEndian>()?;
    anyhow::ensure!(n_attributes >= 0, "corrupt .hic: negative attribute count");
    for _ in 0..n_attributes {
        let _key = read_cstring(file)?;
        let _value = read_cstring(file)?;
    }

    let n_chromosomes = file.read_i32::<LittleEndian>()?;
    anyhow::ensure!(
        n_chromosomes >= 0,
        "corrupt .hic: negative chromosome count"
    );
    let mut chromosomes = Vec::with_capacity(n_chromosomes as usize);
    for idx in 0..n_chromosomes {
        let name = read_cstring(file)?;
        let length = if version >= 9 {
            let v = file.read_i64::<LittleEndian>()?;
            anyhow::ensure!(v >= 0, "corrupt .hic: negative chromosome length");
            v as u64
        } else {
            let v = file.read_i32::<LittleEndian>()?;
            anyhow::ensure!(v >= 0, "corrupt .hic: negative chromosome length");
            v as u64
        };
        chromosomes.push(Chromosome {
            index: idx,
            name,
            length,
        });
    }

    let n_bp_resolutions = file.read_i32::<LittleEndian>()?;
    let mut resolutions = Vec::with_capacity(n_bp_resolutions as usize);
    for _ in 0..n_bp_resolutions {
        resolutions.push(file.read_i32::<LittleEndian>()? as u32);
    }

    Ok(HicHeader {
        version,
        master_index,
        chromosomes,
        resolutions,
    })
}

fn pick_closest_resolution(resolutions: &[u32], target: u32) -> Result<u32> {
    resolutions
        .iter()
        .copied()
        .min_by_key(|res| res.abs_diff(target))
        .context("No BP resolutions found in .hic header")
}

fn read_pair_offsets(file: &mut File, master_index: u64) -> Result<HashMap<String, u64>> {
    file.seek(SeekFrom::Start(master_index))?;
    let _n_bytes = file.read_i32::<LittleEndian>()?;
    let n_entries = file.read_i32::<LittleEndian>()?;
    anyhow::ensure!(n_entries >= 0, "corrupt .hic: negative pair entry count");

    let mut offsets = HashMap::with_capacity(n_entries as usize);
    for _ in 0..n_entries {
        let key = read_cstring(file)?;
        let raw = file.read_i64::<LittleEndian>()?;
        anyhow::ensure!(raw >= 0, "corrupt .hic: negative pair file offset");
        let _size_in_bytes = file.read_i32::<LittleEndian>()?;
        offsets.insert(key, raw as u64);
    }
    Ok(offsets)
}

fn read_block_directory(
    file: &mut File,
    pair_filepos: u64,
    unit: &str,
    binsize: i32,
) -> Result<Vec<BlockEntry>> {
    file.seek(SeekFrom::Start(pair_filepos))?;
    let _c1 = file.read_i32::<LittleEndian>()?;
    let _c2 = file.read_i32::<LittleEndian>()?;
    let n_resolutions = file.read_i32::<LittleEndian>()?;

    for _ in 0..n_resolutions {
        let unit_name = read_cstring(file)?;
        file.seek(SeekFrom::Current((5 * 4) as i64))?;
        let entry_binsize = file.read_i32::<LittleEndian>()?;
        let _block_bin_count = file.read_i32::<LittleEndian>()?;
        let _block_col_count = file.read_i32::<LittleEndian>()?;
        let n_blocks = file.read_i32::<LittleEndian>()?;

        if unit_name == unit && entry_binsize == binsize {
            let mut blocks = Vec::with_capacity(n_blocks as usize);
            for _ in 0..n_blocks {
                let _block_id = file.read_i32::<LittleEndian>()?;
                let filepos = file.read_i64::<LittleEndian>()? as u64;
                let size = file.read_i32::<LittleEndian>()? as u32;
                blocks.push(BlockEntry { filepos, size });
            }
            return Ok(blocks);
        }

        file.seek(SeekFrom::Current((n_blocks as i64) * 16))?;
    }

    bail!("Requested BP resolution not found in .hic matrix directory")
}

fn read_block(file: &mut File, version: i32, block: &BlockEntry) -> Result<Vec<ContactRecord>> {
    file.seek(SeekFrom::Start(block.filepos))?;
    let mut compressed = vec![0u8; block.size as usize];
    file.read_exact(&mut compressed)?;

    let mut decoder = ZlibDecoder::new(&compressed[..]);
    let mut uncompressed = Vec::new();
    decoder.read_to_end(&mut uncompressed)?;

    let mut cursor = Cursor::new(uncompressed);
    let n_records = cursor.read_i32::<LittleEndian>()? as usize;

    if version < 7 {
        let mut records = Vec::with_capacity(n_records);
        for _ in 0..n_records {
            let x = cursor.read_i32::<LittleEndian>()? as usize;
            let y = cursor.read_i32::<LittleEndian>()? as usize;
            let count = cursor.read_f32::<LittleEndian>()? as f64;
            records.push(ContactRecord {
                bin_x: x,
                bin_y: y,
                count,
            });
        }
        return Ok(records);
    }

    let bin_x_offset = cursor.read_i32::<LittleEndian>()?;
    let bin_y_offset = cursor.read_i32::<LittleEndian>()?;
    let use_short = cursor.read_i8()?;
    let block_type = cursor.read_i8()?;

    let mut records = Vec::with_capacity(n_records);

    match block_type {
        1 => {
            let row_count = cursor.read_i16::<LittleEndian>()? as usize;
            for _ in 0..row_count {
                let y = cursor.read_i16::<LittleEndian>()? as i32 + bin_y_offset;
                let col_count = cursor.read_i16::<LittleEndian>()? as usize;
                for _ in 0..col_count {
                    let x = cursor.read_i16::<LittleEndian>()? as i32 + bin_x_offset;
                    let count = if use_short == 0 {
                        cursor.read_i16::<LittleEndian>()? as f64
                    } else {
                        cursor.read_f32::<LittleEndian>()? as f64
                    };
                    records.push(ContactRecord {
                        bin_x: x as usize,
                        bin_y: y as usize,
                        count,
                    });
                }
            }
        }
        2 => {
            let n_pts = cursor.read_i32::<LittleEndian>()? as usize;
            let width = cursor.read_i16::<LittleEndian>()? as usize;
            for i in 0..n_pts {
                let row = i / width;
                let col = i % width;
                let x = (bin_x_offset as usize) + col;
                let y = (bin_y_offset as usize) + row;

                if use_short == 0 {
                    let count = cursor.read_i16::<LittleEndian>()?;
                    if count != i16::MIN {
                        records.push(ContactRecord {
                            bin_x: x,
                            bin_y: y,
                            count: count as f64,
                        });
                    }
                } else {
                    let count = cursor.read_f32::<LittleEndian>()?;
                    if !count.is_nan() {
                        records.push(ContactRecord {
                            bin_x: x,
                            bin_y: y,
                            count: count as f64,
                        });
                    }
                }
            }
        }
        other => bail!("Unsupported .hic block type: {other}"),
    }

    Ok(records)
}

fn read_cstring<R: Read>(reader: &mut R) -> Result<String> {
    let mut bytes = Vec::new();
    loop {
        let mut byte = [0u8; 1];
        reader.read_exact(&mut byte)?;
        if byte[0] == 0 {
            break;
        }
        bytes.push(byte[0]);
    }
    Ok(String::from_utf8(bytes)?)
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::write::ZlibEncoder;
    use flate2::Compression;
    use tempfile::NamedTempFile;

    #[test]
    fn picks_closest_resolution() {
        let chosen = pick_closest_resolution(&[10_000, 50_000, 100_000], 60_000).unwrap();
        assert_eq!(chosen, 50_000);
    }

    #[test]
    fn decodes_type2_block() {
        let mut payload = Vec::new();
        payload.write_i32::<LittleEndian>(4).unwrap();
        payload.write_i32::<LittleEndian>(0).unwrap();
        payload.write_i32::<LittleEndian>(0).unwrap();
        payload.write_i8(0).unwrap();
        payload.write_i8(2).unwrap();
        payload.write_i32::<LittleEndian>(4).unwrap();
        payload.write_i16::<LittleEndian>(2).unwrap();
        payload.write_i16::<LittleEndian>(1).unwrap();
        payload.write_i16::<LittleEndian>(2).unwrap();
        payload.write_i16::<LittleEndian>(3).unwrap();
        payload.write_i16::<LittleEndian>(4).unwrap();

        let mut encoder = ZlibEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(&payload).unwrap();
        let compressed = encoder.finish().unwrap();

        let mut file = NamedTempFile::new().unwrap();
        file.write_all(&compressed).unwrap();

        let block = BlockEntry {
            filepos: 0,
            size: compressed.len() as u32,
        };
        let mut fh = file.reopen().unwrap();
        let records = read_block(&mut fh, 8, &block).unwrap();

        assert_eq!(records.len(), 4);
        assert_eq!(records[0].bin_x, 0);
        assert_eq!(records[0].bin_y, 0);
        assert_eq!(records[0].count, 1.0);
        assert_eq!(records[3].bin_x, 1);
        assert_eq!(records[3].bin_y, 1);
        assert_eq!(records[3].count, 4.0);
    }

    #[test]
    fn reads_minimal_hic_counts() {
        let file = build_minimal_hic_file().unwrap();
        let counts = read_hic_counts(file.path().to_str().unwrap(), 60).unwrap();

        assert_eq!(counts.len(), 2);
        assert_eq!(counts[0].chrom, "chr1");
        assert_eq!(counts[0].start, 0);
        assert_eq!(counts[0].end, 50);
        assert_eq!(counts[0].count, 7);
        assert_eq!(counts[1].start, 50);
        assert_eq!(counts[1].end, 100);
        assert_eq!(counts[1].count, 5);
    }

    fn build_minimal_hic_file() -> Result<NamedTempFile> {
        let mut payload = Vec::new();
        payload.write_i32::<LittleEndian>(3)?;
        payload.write_i32::<LittleEndian>(0)?;
        payload.write_i32::<LittleEndian>(0)?;
        payload.write_i8(0)?;
        payload.write_i8(1)?;
        payload.write_i16::<LittleEndian>(2)?;
        payload.write_i16::<LittleEndian>(0)?;
        payload.write_i16::<LittleEndian>(2)?;
        payload.write_i16::<LittleEndian>(0)?;
        payload.write_i16::<LittleEndian>(5)?;
        payload.write_i16::<LittleEndian>(1)?;
        payload.write_i16::<LittleEndian>(2)?;
        payload.write_i16::<LittleEndian>(1)?;
        payload.write_i16::<LittleEndian>(1)?;
        payload.write_i16::<LittleEndian>(1)?;
        payload.write_i16::<LittleEndian>(3)?;

        let mut encoder = ZlibEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(&payload)?;
        let compressed_block = encoder.finish()?;

        let mut bytes = Vec::new();
        bytes.extend_from_slice(b"HIC\0");
        bytes.write_i32::<LittleEndian>(8)?;
        bytes.write_i64::<LittleEndian>(0)?; // placeholder master index
        bytes.extend_from_slice(b"test\0");
        bytes.write_i32::<LittleEndian>(0)?; // attributes
        bytes.write_i32::<LittleEndian>(1)?; // chromosomes
        bytes.extend_from_slice(b"chr1\0");
        bytes.write_i32::<LittleEndian>(100)?;
        bytes.write_i32::<LittleEndian>(1)?; // resolutions
        bytes.write_i32::<LittleEndian>(50)?;

        let master_index = bytes.len() as u64;

        bytes.write_i32::<LittleEndian>(0)?; // nBytes placeholder
        bytes.write_i32::<LittleEndian>(1)?; // nEntries
        bytes.extend_from_slice(b"0_0\0");
        let pair_offset_placeholder = bytes.len();
        bytes.write_i64::<LittleEndian>(0)?;
        bytes.write_i32::<LittleEndian>(0)?;

        let pair_offset = bytes.len() as u64;
        bytes.write_i32::<LittleEndian>(0)?; // c1
        bytes.write_i32::<LittleEndian>(0)?; // c2
        bytes.write_i32::<LittleEndian>(1)?; // nRes
        bytes.extend_from_slice(b"BP\0");
        for _ in 0..5 {
            bytes.write_i32::<LittleEndian>(0)?;
        }
        bytes.write_i32::<LittleEndian>(50)?; // binsize
        bytes.write_i32::<LittleEndian>(2)?; // blockBinCount
        bytes.write_i32::<LittleEndian>(2)?; // blockColCount
        bytes.write_i32::<LittleEndian>(1)?; // nBlocks
        bytes.write_i32::<LittleEndian>(0)?; // block id
        let block_offset_placeholder = bytes.len();
        bytes.write_i64::<LittleEndian>(0)?;
        bytes.write_i32::<LittleEndian>(compressed_block.len() as i32)?;

        let block_offset = bytes.len() as u64;
        bytes.extend_from_slice(&compressed_block);

        {
            let mut cur = Cursor::new(&mut bytes);
            cur.seek(SeekFrom::Start(4))?;
            cur.write_i32::<LittleEndian>(8)?;
            cur.write_i64::<LittleEndian>(master_index as i64)?;
            cur.seek(SeekFrom::Start(pair_offset_placeholder as u64))?;
            cur.write_i64::<LittleEndian>(pair_offset as i64)?;
            cur.seek(SeekFrom::Start(block_offset_placeholder as u64))?;
            cur.write_i64::<LittleEndian>(block_offset as i64)?;
        }

        let mut file = NamedTempFile::new()?;
        file.write_all(&bytes)?;
        file.flush()?;
        Ok(file)
    }
}
