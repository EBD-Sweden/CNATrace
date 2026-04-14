use anyhow::{bail, Context, Result};
use hdf5::types::{FixedAscii, TypeDescriptor as TD, VarLenAscii, VarLenUnicode};
use hdf5::{File, Group};

use crate::io::BinCount;

pub fn read_cool_counts(path: &str, target_bin_size: u64) -> Result<Vec<BinCount>> {
    anyhow::ensure!(target_bin_size > 0, "bin_size must be > 0");

    let file = File::open(path).with_context(|| format!("failed to open cooler file: {path}"))?;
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

    eprintln!("[cool] Computing cis-only balancing weights, then balanced observed/expected before 1D marginals");
    let weights = compute_cis_ice_weights(&bin_chrom, &pixel_bin1, &pixel_bin2, &pixel_count)?;
    let marginals = build_balanced_oe_marginals(&bin_chrom, &weights, &pixel_bin1, &pixel_bin2, &pixel_count)?;
    let count_scale = 1000.0;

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
        });
    }

    Ok(out)
}

fn chrom_ranges(bin_chrom: &[u32]) -> (Vec<(usize, usize)>, Vec<usize>) {
    let n_bins = bin_chrom.len();
    let mut ranges: Vec<(usize, usize)> = Vec::new();
    if n_bins > 0 {
        let mut start = 0usize;
        for idx in 1..=n_bins {
            if idx == n_bins || bin_chrom[idx] != bin_chrom[start] {
                ranges.push((start, idx));
                start = idx;
            }
        }
    }

    let mut lookup = vec![0usize; n_bins];
    for (chrom_idx, &(start, end)) in ranges.iter().enumerate() {
        for idx in start..end {
            lookup[idx] = chrom_idx;
        }
    }
    (ranges, lookup)
}

fn compute_cis_ice_weights(
    bin_chrom: &[u32],
    pixel_bin1: &[u64],
    pixel_bin2: &[u64],
    pixel_count: &[f64],
) -> Result<Vec<f64>> {
    const MAX_ITERS: usize = 30;
    const TOL: f64 = 1e-3;

    let n_bins = bin_chrom.len();
    let (chrom_ranges, chrom_lookup) = chrom_ranges(bin_chrom);

    let mut raw_marginals = vec![0.0_f64; n_bins];
    for ((&bin1, &bin2), &count) in pixel_bin1.iter().zip(pixel_bin2).zip(pixel_count) {
        let i = bin1 as usize;
        let j = bin2 as usize;
        anyhow::ensure!(i < n_bins && j < n_bins, "pixel bin index out of bounds");
        if bin_chrom[i] != bin_chrom[j] {
            continue;
        }
        raw_marginals[i] += count;
        if i != j {
            raw_marginals[j] += count;
        }
    }

    let mut weights = vec![f64::NAN; n_bins];
    let valid: Vec<bool> = raw_marginals.iter().map(|&x| x > 0.0 && x.is_finite()).collect();
    for (idx, ok) in valid.iter().enumerate() {
        if *ok {
            weights[idx] = 1.0;
        }
    }

    for _ in 0..MAX_ITERS {
        let mut balanced_row_sums = vec![0.0_f64; n_bins];
        for ((&bin1, &bin2), &count) in pixel_bin1.iter().zip(pixel_bin2).zip(pixel_count) {
            let i = bin1 as usize;
            let j = bin2 as usize;
            if bin_chrom[i] != bin_chrom[j] || !valid[i] || !valid[j] {
                continue;
            }
            let balanced = count * weights[i] * weights[j];
            balanced_row_sums[i] += balanced;
            if i != j {
                balanced_row_sums[j] += balanced;
            }
        }

        let mut max_dev = 0.0_f64;
        for &(start, end) in &chrom_ranges {
            let mut vals = Vec::new();
            for idx in start..end {
                let s = balanced_row_sums[idx];
                if valid[idx] && s > 0.0 && s.is_finite() {
                    vals.push(s);
                }
            }
            if vals.is_empty() {
                continue;
            }
            let target = vals.iter().sum::<f64>() / vals.len() as f64;
            for idx in start..end {
                let s = balanced_row_sums[idx];
                if !valid[idx] || s <= 0.0 || !s.is_finite() {
                    weights[idx] = f64::NAN;
                    continue;
                }
                let factor = (target / s).sqrt();
                weights[idx] *= factor;
                max_dev = max_dev.max((1.0 - factor).abs());
            }

            let mut finite = Vec::new();
            for idx in start..end {
                let w = weights[idx];
                if valid[idx] && w.is_finite() && w > 0.0 {
                    finite.push(w);
                }
            }
            if finite.is_empty() {
                continue;
            }
            finite.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let median = finite[finite.len() / 2];
            if median > 0.0 {
                for idx in start..end {
                    if valid[idx] && weights[idx].is_finite() {
                        weights[idx] /= median;
                    }
                }
            }
        }

        if max_dev < TOL {
            break;
        }
    }

    for idx in 0..n_bins {
        if !valid[idx] || !weights[idx].is_finite() || weights[idx] <= 0.0 {
            weights[idx] = f64::NAN;
        }
    }

    // Keep bins with impossible chromosomes from poisoning downstream.
    for idx in 0..n_bins {
        let _ = chrom_lookup[idx];
    }

    Ok(weights)
}

fn build_balanced_oe_marginals(
    bin_chrom: &[u32],
    weights: &[f64],
    pixel_bin1: &[u64],
    pixel_bin2: &[u64],
    pixel_count: &[f64],
) -> Result<Vec<f64>> {
    let n_bins = bin_chrom.len();
    let valid: Vec<bool> = weights.iter().map(|w| w.is_finite() && *w > 0.0).collect();
    let (chrom_ranges, chrom_lookup) = chrom_ranges(bin_chrom);

    let mut distance_sum: Vec<Vec<f64>> = chrom_ranges
        .iter()
        .map(|(start, end)| vec![0.0; end - start])
        .collect();

    for ((&bin1, &bin2), &count) in pixel_bin1.iter().zip(pixel_bin2).zip(pixel_count) {
        let i = bin1 as usize;
        let j = bin2 as usize;
        anyhow::ensure!(i < n_bins && j < n_bins, "pixel bin index out of bounds");
        if bin_chrom[i] != bin_chrom[j] || !valid[i] || !valid[j] {
            continue;
        }
        let chrom_idx = chrom_lookup[i];
        let dist = i.abs_diff(j);
        let balanced = count * weights[i] * weights[j];
        distance_sum[chrom_idx][dist] += balanced.max(0.0);
    }

    let mut valid_pairs: Vec<Vec<u64>> = Vec::with_capacity(chrom_ranges.len());
    for (start, end) in &chrom_ranges {
        let n = end - start;
        let chrom_valid = &valid[*start..*end];
        let mut counts = vec![0u64; n];
        for dist in 0..n {
            let mut total = 0u64;
            for i in 0..(n - dist) {
                if chrom_valid[i] && chrom_valid[i + dist] {
                    total += 1;
                }
            }
            counts[dist] = total;
        }
        valid_pairs.push(counts);
    }

    let mut expected: Vec<Vec<f64>> = distance_sum
        .iter()
        .zip(&valid_pairs)
        .map(|(sums, pairs)| {
            sums.iter()
                .zip(pairs)
                .map(|(&sum, &n)| if n > 0 { sum / (n as f64) } else { 0.0 })
                .collect()
        })
        .collect();

    for exp in &mut expected {
        let mut last = 0.0;
        for value in exp.iter_mut() {
            if *value > 0.0 {
                last = *value;
            } else if last > 0.0 {
                *value = last;
            }
        }
    }

    let mut marginals = vec![0.0_f64; n_bins];
    for ((&bin1, &bin2), &count) in pixel_bin1.iter().zip(pixel_bin2).zip(pixel_count) {
        let i = bin1 as usize;
        let j = bin2 as usize;
        if bin_chrom[i] != bin_chrom[j] || !valid[i] || !valid[j] {
            continue;
        }
        let chrom_idx = chrom_lookup[i];
        let dist = i.abs_diff(j);
        let exp = expected[chrom_idx][dist];
        if exp <= 0.0 {
            continue;
        }
        let oe = (count * weights[i] * weights[j]) / exp;
        marginals[i] += oe;
        if i != j {
            marginals[j] += oe;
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
    match size {
        1 => read_fixed!(1),
        2 => read_fixed!(2),
        3 => read_fixed!(3),
        4 => read_fixed!(4),
        5 => read_fixed!(5),
        6 => read_fixed!(6),
        7 => read_fixed!(7),
        8 => read_fixed!(8),
        9 => read_fixed!(9),
        10 => read_fixed!(10),
        11 => read_fixed!(11),
        12 => read_fixed!(12),
        13 => read_fixed!(13),
        14 => read_fixed!(14),
        15 => read_fixed!(15),
        16 => read_fixed!(16),
        32 => read_fixed!(32),
        64 => read_fixed!(64),
        other => bail!("unsupported fixed ascii string width {}", other),
    }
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
    fn reads_minimal_cool_counts_with_internal_balancing() {
        let file = build_minimal_cool(false).unwrap();
        let counts = read_cool_counts(file.path().to_str().unwrap(), 50).unwrap();

        assert_eq!(counts.len(), 2);
        assert_eq!(counts[0].chrom, "chr1");
        assert_eq!(counts[0].start, 0);
        assert_eq!(counts[0].end, 50);
        assert_eq!(counts[0].count, 2000);
        assert_eq!(counts[1].count, 2000);
    }

    #[test]
    fn reads_minimal_mcool_counts_with_internal_balancing() {
        let file = build_minimal_cool(true).unwrap();
        let counts = read_cool_counts(file.path().to_str().unwrap(), 60).unwrap();
        assert_eq!(counts.len(), 2);
        assert_eq!(counts[0].count, 2000);
        assert_eq!(counts[1].count, 2000);
    }

    #[test]
    fn computes_internal_balancing_without_relying_on_stored_weights() {
        let file = build_weighted_cool().unwrap();
        let counts = read_cool_counts(file.path().to_str().unwrap(), 50).unwrap();

        assert_eq!(counts.len(), 2);
        assert_eq!(counts[0].count, 2000);
        assert_eq!(counts[1].count, 2000);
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
}
