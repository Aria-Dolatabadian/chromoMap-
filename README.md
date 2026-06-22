# chromoMap example data  (headered edition)

Synthetic, internally-consistent input files for the chromoMap R package.
Each file now has a **header row** so every column is self-documenting.

> IMPORTANT: chromoMap's own file reader assumes **no header**. Do **not** pass
> these files to `chromoMap()` by path. The accompanying script
> `chromoMap_full_analysis.R` reads them with `read.table(..., header = TRUE)`
> and feeds chromoMap its **data.frame input mode** (which ignores column names
> and uses column order only). That's why the files are readable *and* still work.

## Chromosome coordinate files
Columns: `chrom_name`, `chrom_start`, `chrom_end` [, `centromere_start`]

| file | notes |
|------|-------|
| `chr_file_without_centromere.txt` | chr1 (1-1000), chr2 (1-700) |
| `chr_file_with_centromere.txt`    | + `centromere_start` column |
| `chr_file_segment.txt`            | 3 longer chromosomes (chord demo) |

## Annotation files
Columns: `element_name`, `chrom_name`, `element_start`, `element_end` [, data ...]

| file | extra column(s) | used for |
|------|-----------------|----------|
| `annotation_pos.txt`              | `data_value` 1..100      | basic / bar / heatmap |
| `annotation_pos_and_neg.txt`      | `data_value` -150..150   | heatmap / scatter / tags / 2D |
| `annotation_secondary_cat.txt`    | `data_value` + `category`| multi-factor scatter |
| `annotation_categorical.txt`      | `group` (type1/type2)    | DiscreteColorMaps / 2D categorical |
| `annotation_segments.txt`         | (none) gene exons        | segment annotation |
| `annotation_hyperlinks.txt`       | `hyperlink`              | hyperlinks demo |
| `annotation_links.txt`            | `data_value` (205 rows)  | chromLinks edges |
| `annotation_segment_features.txt` | `category` (cat1..cat3)  | chromLinks chords |

## Link tables
Columns: `feature1`, `ploidy1`, `feature2`, `ploidy2` [, link value/category]

| file | 5th column |
|------|------------|
| `link_data_numeric.txt`     | `link_value` (78..100) |
| `link_data_categorical.txt` | `link_category` (A/B/C/D) |
| `link_data_segment.txt`     | `link_category` (cat1..cat3) |

All element names are unique, all coordinates fall within chromosome bounds,
and link tables only reference existing annotation names.
