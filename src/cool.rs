use crate::io::BinStatus;
use anyhow::{bail, Context, Result};
use hdf5::types::{FixedAscii, TypeDescriptor as TD, VarLenAscii, VarLenUnicode};
use hdf5::{File, Group};

use crate::io::BinCount;

/// Chromosome lengths from a cooler's `chroms` table — the .cool/.hic equivalent of
/// the BAM header, so this field is not BAM-only.
pub fn chrom_lengths_from_cool(
    path: &str,
    target_bin_size: u64,
) -> Result<(std::collections::BTreeMap<String, u64>, usize)> {
    let file = File::open(path).with_context(|| format!("opening cooler {path}"))?;
    let group = if file.link_exists("chroms") && file.link_exists("bins") {
        file.group("/")?
    } else {
        select_mcool_group(&file, target_bin_size)?
    };
    let names = read_string_dataset(&group.dataset("chroms/name")?)?;
    let lengths = read_u64_dataset(&group.dataset("chroms/length")?)?;
    // Same contract as the BAM path: record everything, filter only at display time.
    let all: Vec<(String, u64)> = names
        .iter()
        .zip(lengths.iter())
        .filter(|(_, l)| **l > 0)
        .map(|(n, l)| (n.clone(), *l))
        .collect();
    Ok(crate::count::cap_contigs(all))
}

pub fn read_cool_counts(path: &str, target_bin_size: u64) -> Result<Vec<BinCount>> {
    anyhow::ensure!(target_bin_size > 0, "bin_size must be > 0");

    // HDF5 takes an advisory lock on open. That fails on most NFS/Lustre mounts,
    // and whenever another process still holds the file — a read-only reader has
    // no need for it, so retry without locking rather than making the user guess.
    // Locking is already disabled process-wide in main(), before HDF5 can
    // initialise — the only point at which HDF5 reads HDF5_USE_FILE_LOCKING. This
    // used to retry here with set_var, which could never work: by the time any
    // .cool has been opened the library is long initialised, so the retry was a
    // no-op dressed up as a fallback, and the failure it claimed to handle stayed
    // ~1-in-3 under parallel access.
    let file = File::open(path).with_context(|| {
        format!(
            "failed to open cooler file: {path}. \
If this is a locking error on NFS/Lustre, try HDF5_USE_FILE_LOCKING=FALSE (cnatrace \
sets that itself unless you have set it to something else)."
        )
    })?;
    if file.link_exists("chroms") && file.link_exists("bins") && file.link_exists("pixels") {
        read_cool_group_counts(&file)
    } else if file.link_exists("resolutions") {
        let group = select_mcool_group(&file, target_bin_size)?;
        read_cool_group_counts(&group)
    } else {
        bail!("file is neither a standard .cool root nor an .mcool /resolutions container")
    }
}

fn select_mcool_group(file: &File, target_bin_size: u64) -> Result<Group> {
    let resolutions = file
        .group("resolutions")
        .context(".mcool file missing /resolutions group")?;
    let member_names = resolutions.member_names()?;
    let mut parsed = Vec::new();
    for name in member_names {
        if let Ok(value) = name.parse::<u64>() {
            parsed.push((value, name));
        }
    }
    let (_, selected_name) = parsed
        .into_iter()
        .min_by_key(|(value, _)| value.abs_diff(target_bin_size))
        .context(".mcool file has no numeric resolution groups")?;
    eprintln!("[cool] Using .mcool resolution {}bp", selected_name);
    resolutions.group(&selected_name).with_context(|| {
        format!(
            "failed to open selected .mcool resolution group: {}",
            selected_name
        )
    })
}

fn read_cool_group_counts(group: &Group) -> Result<Vec<BinCount>> {
    let storage_mode =
        read_attr_string(group, "storage-mode").unwrap_or_else(|_| "symmetric-upper".to_string());
    if storage_mode != "symmetric-upper" {
        bail!(
            "Unsupported cooler storage-mode '{}'; only 'symmetric-upper' is supported natively right now",
            storage_mode
        );
    }

    let chrom_names = read_string_dataset(&group.dataset("chroms/name")?)?;
    let chrom_lengths = read_u64_dataset(&group.dataset("chroms/length")?)?;
    let bin_chrom = read_u32_dataset(&group.dataset("bins/chrom")?)?;
    let bin_start = read_u64_dataset(&group.dataset("bins/start")?)?;
    let bin_end = read_u64_dataset(&group.dataset("bins/end")?)?;
    let pixel_bin1 = read_u64_dataset(&group.dataset("pixels/bin1_id")?)?;
    let pixel_bin2 = read_u64_dataset(&group.dataset("pixels/bin2_id")?)?;
    let pixel_count = read_f64_dataset(&group.dataset("pixels/count")?)?;

    anyhow::ensure!(
        bin_chrom.len() == bin_start.len() && bin_start.len() == bin_end.len(),
        "cooler bins datasets have mismatched lengths"
    );
    anyhow::ensure!(
        pixel_bin1.len() == pixel_bin2.len() && pixel_bin2.len() == pixel_count.len(),
        "cooler pixel datasets have mismatched lengths"
    );

    eprintln!("[cool] Using raw cis-only marginals before 1D output");
    let marginals = build_raw_cis_marginals(&bin_chrom, &pixel_bin1, &pixel_bin2, &pixel_count)?;
    let count_scale = 1.0;

    let mut out = Vec::with_capacity(bin_start.len());
    for idx in 0..bin_start.len() {
        let chrom_idx = bin_chrom[idx] as usize;
        let chrom = chrom_names
            .get(chrom_idx)
            .with_context(|| {
                format!(
                    "bin {} references unknown chromosome index {}",
                    idx, chrom_idx
                )
            })?
            .clone();
        let _chrom_len = chrom_lengths
            .get(chrom_idx)
            .with_context(|| format!("chromosome length missing for index {}", chrom_idx))?;
        let scaled = (marginals[idx].max(0.0) * count_scale).round();
        out.push(BinCount {
            chrom,
            start: bin_start[idx],
            end: bin_end[idx],
            count: scaled.max(0.0) as u64,
            gc: 0.0,
            status: BinStatus::Ok,
        });
    }

    Ok(out)
}

fn build_raw_cis_marginals(
    bin_chrom: &[u32],
    pixel_bin1: &[u64],
    pixel_bin2: &[u64],
    pixel_count: &[f64],
) -> Result<Vec<f64>> {
    let n_bins = bin_chrom.len();
    let mut marginals = vec![0.0_f64; n_bins];

    for ((&bin1, &bin2), &count) in pixel_bin1.iter().zip(pixel_bin2).zip(pixel_count) {
        let i = bin1 as usize;
        let j = bin2 as usize;
        anyhow::ensure!(i < n_bins && j < n_bins, "pixel bin index out of bounds");
        if bin_chrom[i] != bin_chrom[j] {
            continue;
        }
        marginals[i] += count;
        if i != j {
            marginals[j] += count;
        }
    }

    Ok(marginals)
}

fn read_attr_string(group: &Group, name: &str) -> Result<String> {
    let attr = group.attr(name)?;
    if let Ok(value) = attr.as_reader().read_scalar::<VarLenUnicode>() {
        return Ok(value.as_str().to_string());
    }
    if let Ok(value) = attr.as_reader().read_scalar::<VarLenAscii>() {
        return Ok(value.as_str().to_string());
    }
    bail!(
        "failed to read string attribute '{}{}'",
        group.name(),
        format!("/{}", name)
    )
}

fn read_string_dataset(ds: &hdf5::Dataset) -> Result<Vec<String>> {
    if let Ok(values) = ds.read_1d::<VarLenUnicode>() {
        return Ok(values.iter().map(|v| v.as_str().to_string()).collect());
    }
    if let Ok(values) = ds.read_1d::<VarLenAscii>() {
        return Ok(values.iter().map(|v| v.as_str().to_string()).collect());
    }
    match ds.dtype()?.to_descriptor()? {
        TD::FixedAscii(size) => read_fixed_ascii_strings(ds, size),
        TD::FixedUnicode(size) => {
            bail!(
                "fixed unicode string datasets of size {} are not yet supported",
                size
            )
        }
        other => bail!("unsupported string dataset type: {:?}", other),
    }
}

fn read_fixed_ascii_strings(ds: &hdf5::Dataset, size: usize) -> Result<Vec<String>> {
    macro_rules! read_fixed {
        ($n:expr) => {{
            let arr = ds.read_1d::<FixedAscii<$n>>()?;
            return Ok(arr.iter().map(|v| v.as_str().to_string()).collect());
        }};
    }
    macro_rules! match_fixed_ascii_widths {
        ($($n:expr),* $(,)?) => {
            match size {
                $( $n => read_fixed!($n), )*
                other => bail!("unsupported fixed ascii string width {}", other),
            }
        };
    }
    match_fixed_ascii_widths!(
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25,
        26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48,
        49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63, 64, 128, 256,
    )
}

fn read_u64_dataset(ds: &hdf5::Dataset) -> Result<Vec<u64>> {
    if let Ok(values) = ds.read_1d::<u64>() {
        return Ok(values.to_vec());
    }
    if let Ok(values) = ds.read_1d::<i64>() {
        return values
            .iter()
            .map(|&v| u64::try_from(v).context("negative value in integer dataset"))
            .collect();
    }
    if let Ok(values) = ds.read_1d::<u32>() {
        return Ok(values.iter().map(|&v| v as u64).collect());
    }
    if let Ok(values) = ds.read_1d::<i32>() {
        return values
            .iter()
            .map(|&v| u64::try_from(v).context("negative value in integer dataset"))
            .collect();
    }
    bail!("unsupported integer dataset type for {}", ds.name());
}

fn read_u32_dataset(ds: &hdf5::Dataset) -> Result<Vec<u32>> {
    if let Ok(values) = ds.read_1d::<u32>() {
        return Ok(values.to_vec());
    }
    if let Ok(values) = ds.read_1d::<i32>() {
        return values
            .iter()
            .map(|&v| u32::try_from(v).context("negative value in chrom index dataset"))
            .collect();
    }
    if let Ok(values) = ds.read_1d::<u64>() {
        return values
            .iter()
            .map(|&v| u32::try_from(v).context("chrom index does not fit in u32"))
            .collect();
    }
    bail!("unsupported chrom index dataset type for {}", ds.name());
}

fn read_f64_dataset(ds: &hdf5::Dataset) -> Result<Vec<f64>> {
    if let Ok(values) = ds.read_1d::<f64>() {
        return Ok(values.to_vec());
    }
    if let Ok(values) = ds.read_1d::<f32>() {
        return Ok(values.iter().map(|&v| v as f64).collect());
    }
    if let Ok(values) = ds.read_1d::<u32>() {
        return Ok(values.iter().map(|&v| v as f64).collect());
    }
    if let Ok(values) = ds.read_1d::<i32>() {
        return Ok(values.iter().map(|&v| v as f64).collect());
    }
    if let Ok(values) = ds.read_1d::<u64>() {
        return Ok(values.iter().map(|&v| v as f64).collect());
    }
    bail!("unsupported count dataset type for {}", ds.name());
}

#[cfg(test)]
mod tests {
    use super::*;
    use hdf5::types::{FixedAscii, VarLenUnicode};
    use std::str::FromStr;
    use tempfile::NamedTempFile;

    #[test]
    fn reads_minimal_cool_counts_with_raw_cis_marginals() {
        let file = build_minimal_cool(false).unwrap();
        let counts = read_cool_counts(file.path().to_str().unwrap(), 50).unwrap();

        assert_eq!(counts.len(), 2);
        assert_eq!(counts[0].chrom, "chr1");
        assert_eq!(counts[0].start, 0);
        assert_eq!(counts[0].end, 50);
        assert_eq!(counts[0].count, 7);
        assert_eq!(counts[1].count, 5);
    }

    #[test]
    fn reads_minimal_mcool_counts_with_raw_cis_marginals() {
        let file = build_minimal_cool(true).unwrap();
        let counts = read_cool_counts(file.path().to_str().unwrap(), 60).unwrap();
        assert_eq!(counts.len(), 2);
        assert_eq!(counts[0].count, 7);
        assert_eq!(counts[1].count, 5);
    }

    #[test]
    fn ignores_stored_weights_for_raw_cis_marginals() {
        let file = build_weighted_cool().unwrap();
        let counts = read_cool_counts(file.path().to_str().unwrap(), 50).unwrap();

        assert_eq!(counts.len(), 2);
        assert_eq!(counts[0].count, 7);
        assert_eq!(counts[1].count, 5);
    }

    #[test]
    fn reads_fixed_ascii_width_23_chrom_names() {
        let file = build_cool_with_chrom_name_width_23().unwrap();
        let counts = read_cool_counts(file.path().to_str().unwrap(), 50).unwrap();

        assert_eq!(counts.len(), 2);
        assert_eq!(counts[0].chrom, "chr_width_23_example");
        assert_eq!(counts[1].chrom, "chr_width_23_example");
    }

    fn build_minimal_cool(as_mcool: bool) -> Result<NamedTempFile> {
        let file = NamedTempFile::new()?;
        let h5 = File::create(file.path())?;

        let group = if as_mcool {
            let resolutions = h5.create_group("resolutions")?;
            resolutions.create_group("50")?
        } else {
            h5.group("/")?
        };

        group
            .new_attr::<u64>()
            .create("bin-size")?
            .write_scalar(&50)?;
        let storage_mode = VarLenUnicode::from_str("symmetric-upper").unwrap();
        group
            .new_attr::<VarLenUnicode>()
            .create("storage-mode")?
            .write_scalar(&storage_mode)?;

        let chroms = group.create_group("chroms")?;
        chroms
            .new_dataset_builder()
            .with_data(&[FixedAscii::<4>::from_ascii("chr1").unwrap()])
            .create("name")?;
        chroms
            .new_dataset_builder()
            .with_data(&[100u64])
            .create("length")?;

        let bins = group.create_group("bins")?;
        bins.new_dataset_builder()
            .with_data(&[0u32, 0u32])
            .create("chrom")?;
        bins.new_dataset_builder()
            .with_data(&[0u64, 50u64])
            .create("start")?;
        bins.new_dataset_builder()
            .with_data(&[50u64, 100u64])
            .create("end")?;

        let pixels = group.create_group("pixels")?;
        pixels
            .new_dataset_builder()
            .with_data(&[0u64, 0u64, 1u64])
            .chunk((3,))
            .deflate(1)
            .create("bin1_id")?;
        pixels
            .new_dataset_builder()
            .with_data(&[0u64, 1u64, 1u64])
            .chunk((3,))
            .deflate(1)
            .create("bin2_id")?;
        pixels
            .new_dataset_builder()
            .with_data(&[5u32, 2u32, 3u32])
            .chunk((3,))
            .deflate(1)
            .create("count")?;

        Ok(file)
    }

    fn build_weighted_cool() -> Result<NamedTempFile> {
        let file = NamedTempFile::new()?;
        let h5 = File::create(file.path())?;
        let group = h5.group("/")?;

        group
            .new_attr::<u64>()
            .create("bin-size")?
            .write_scalar(&50)?;
        let storage_mode = VarLenUnicode::from_str("symmetric-upper").unwrap();
        group
            .new_attr::<VarLenUnicode>()
            .create("storage-mode")?
            .write_scalar(&storage_mode)?;

        let chroms = group.create_group("chroms")?;
        chroms
            .new_dataset_builder()
            .with_data(&[FixedAscii::<4>::from_ascii("chr1").unwrap()])
            .create("name")?;
        chroms
            .new_dataset_builder()
            .with_data(&[100u64])
            .create("length")?;

        let bins = group.create_group("bins")?;
        bins.new_dataset_builder()
            .with_data(&[0u32, 0u32])
            .create("chrom")?;
        bins.new_dataset_builder()
            .with_data(&[0u64, 50u64])
            .create("start")?;
        bins.new_dataset_builder()
            .with_data(&[50u64, 100u64])
            .create("end")?;
        bins.new_dataset_builder()
            .with_data(&[1.0f64, 1.0f64])
            .create("weight")?;

        let pixels = group.create_group("pixels")?;
        pixels
            .new_dataset_builder()
            .with_data(&[0u64, 0u64, 1u64])
            .chunk((3,))
            .deflate(1)
            .create("bin1_id")?;
        pixels
            .new_dataset_builder()
            .with_data(&[0u64, 1u64, 1u64])
            .chunk((3,))
            .deflate(1)
            .create("bin2_id")?;
        pixels
            .new_dataset_builder()
            .with_data(&[5u32, 2u32, 3u32])
            .chunk((3,))
            .deflate(1)
            .create("count")?;

        Ok(file)
    }

    fn build_cool_with_chrom_name_width_23() -> Result<NamedTempFile> {
        let file = NamedTempFile::new()?;
        let h5 = File::create(file.path())?;
        let group = h5.group("/")?;

        group
            .new_attr::<u64>()
            .create("bin-size")?
            .write_scalar(&50)?;
        let storage_mode = VarLenUnicode::from_str("symmetric-upper").unwrap();
        group
            .new_attr::<VarLenUnicode>()
            .create("storage-mode")?
            .write_scalar(&storage_mode)?;

        let chroms = group.create_group("chroms")?;
        chroms
            .new_dataset_builder()
            .with_data(&[FixedAscii::<23>::from_ascii("chr_width_23_example").unwrap()])
            .create("name")?;
        chroms
            .new_dataset_builder()
            .with_data(&[100u64])
            .create("length")?;

        let bins = group.create_group("bins")?;
        bins.new_dataset_builder()
            .with_data(&[0u32, 0u32])
            .create("chrom")?;
        bins.new_dataset_builder()
            .with_data(&[0u64, 50u64])
            .create("start")?;
        bins.new_dataset_builder()
            .with_data(&[50u64, 100u64])
            .create("end")?;

        let pixels = group.create_group("pixels")?;
        pixels
            .new_dataset_builder()
            .with_data(&[0u64, 0u64, 1u64])
            .chunk((3,))
            .deflate(1)
            .create("bin1_id")?;
        pixels
            .new_dataset_builder()
            .with_data(&[0u64, 1u64, 1u64])
            .chunk((3,))
            .deflate(1)
            .create("bin2_id")?;
        pixels
            .new_dataset_builder()
            .with_data(&[5u32, 2u32, 3u32])
            .chunk((3,))
            .deflate(1)
            .create("count")?;

        Ok(file)
    }
}
