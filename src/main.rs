use bio::io::fasta;
use std::io::Write;
use std::fs::File;
use std::process::exit;
use std::collections::HashMap;

use flate2::read::GzDecoder;

fn main() {
    let populations = vec!["ESP099", "F11018", "F11023", "F20048", "F20089", "F34065", "F66014", "F66027", "A17"];
    let output= "./stats.tsv";
    let ref_contigs: [&str; 43] = [
        "MtrunA17Chr0c01_RagTag",
        "MtrunA17Chr0c02_RagTag",
        "MtrunA17Chr0c03_RagTag",
        "MtrunA17Chr0c04_RagTag",
        "MtrunA17Chr0c05_RagTag",
        "MtrunA17Chr0c06_RagTag",
        "MtrunA17Chr0c07_RagTag",
        "MtrunA17Chr0c08_RagTag",
        "MtrunA17Chr0c09_RagTag",
        "MtrunA17Chr0c10_RagTag",
        "MtrunA17Chr0c11_RagTag",
        "MtrunA17Chr0c12_RagTag",
        "MtrunA17Chr0c13_RagTag",
        "MtrunA17Chr0c14_RagTag",
        "MtrunA17Chr0c15_RagTag",
        "MtrunA17Chr0c16_RagTag",
        "MtrunA17Chr0c17_RagTag",
        "MtrunA17Chr0c18_RagTag",
        "MtrunA17Chr0c19_RagTag",
        "MtrunA17Chr0c20_RagTag",
        "MtrunA17Chr0c21_RagTag",
        "MtrunA17Chr0c22_RagTag",
        "MtrunA17Chr0c23_RagTag",
        "MtrunA17Chr0c24_RagTag",
        "MtrunA17Chr0c25_RagTag",
        "MtrunA17Chr0c26_RagTag",
        "MtrunA17Chr0c27_RagTag",
        "MtrunA17Chr0c28_RagTag",
        "MtrunA17Chr0c29_RagTag",
        "MtrunA17Chr0c30_RagTag",
        "MtrunA17Chr0c31_RagTag",
        "MtrunA17Chr0c32_RagTag",
        "MtrunA17Chr1_RagTag",
        "MtrunA17Chr2_RagTag",
        "MtrunA17Chr3_RagTag",
        "MtrunA17Chr4_RagTag",
        "MtrunA17Chr5_RagTag",
        "MtrunA17Chr6_RagTag",
        "MtrunA17Chr7_RagTag",
        "MtrunA17Chr8_RagTag",
        "MtrunA17CP_RagTag",
        "MtrunA17MT_RagTag",
        "Unknown"
    ];

    let mut contig_map: HashMap<&str, [usize; 9]> = HashMap::new();

    for &contig_name in ref_contigs.iter() {
        contig_map.insert(contig_name, [0; 9]);
    }

    for (i, pop) in populations.iter().enumerate() {
        let scaffold_path = format!("/storage/replicated/cirad/projects/GE2POP/2024_AGRODIV/02_results/03_results_on_assembly/03_scaffolds/{}/sorted/{}-M.truncatula.fa.gz", pop, pop);
        let unknown_path = format!("/storage/replicated/cirad/projects/GE2POP/2024_AGRODIV/02_results/03_results_on_assembly/03_scaffolds/{}/sorted/Unknown.fa.gz", pop);

        let scaffold_file = File::open(&scaffold_path).unwrap_or_else(|e| {
            eprintln!("Error opening input file {}: {}", &scaffold_path, e);
            exit(1);
        });

        // Wrap the file reader in a GzDecoder, then a BufReader for efficiency
        let gz_decoder = GzDecoder::new(scaffold_file);
        let reader = fasta::Reader::new(gz_decoder);

        for record in reader.records() {
            match record {
                Ok(rec) => {
                    let contig_name = rec.id();
                    let seq_len = rec.seq().len();

                    if let Some(sizes) = contig_map.get_mut(contig_name) {
                        sizes[i] += seq_len;
                    } else {
                        eprintln!("Warning: Contig {} not found in reference contigs", contig_name);
                    }
                },
                Err(e) => {
                    eprintln!("Error reading record: {}", e);
                }
            }
        }

        let unknown_file = File::open(&unknown_path).unwrap_or_else(|e| {
            eprintln!("Error opening input file {}: {}", &unknown_path, e);
            exit(1);
        });

        // Wrap the file reader in a GzDecoder, then a BufReader for efficiency
        let gz_decoder = GzDecoder::new(unknown_file);
        let reader = fasta::Reader::new(gz_decoder);
        for record in reader.records() {
            match record {
                Ok(rec) => {
                    let seq_len = rec.seq().len();

                    if let Some(sizes) = contig_map.get_mut("Unknown") {
                        sizes[i] += seq_len;
                    } else {
                        eprintln!("Warning: Contig Unknown not found in reference contigs");
                    }
                },
                Err(e) => {
                    eprintln!("Error reading record: {}", e);
                }
            }
        }
    }

    let reference_path = "/storage/replicated/cirad/projects/GE2POP/REFERENCES/MEDICAGO/truncat/genomeA17v5/MtrunA17r5.0-20161119-ANR.genome.fasta";

    // --- Compute and print the size of each contig in the reference ---
    println!("Reference contig sizes:");
    let ref_file = File::open(reference_path).unwrap_or_else(|e| {
        eprintln!("Error opening reference file {}: {}", reference_path, e);
        exit(1);
    });
    let ref_reader = fasta::Reader::new(ref_file);
    for record in ref_reader.records() {
        match record {
            Ok(rec) => {
                let contig_name = rec.id();
                let seq_len = rec.seq().len();
                if let Some(sizes) = contig_map.get_mut(contig_name) {
                    sizes[8] += seq_len; // Store size in the last index for reference contigs
                } else {
                    eprintln!("Warning: Contig {} not found in contig map", contig_name);
                }
            },
            Err(e) => {
                eprintln!("Error reading reference record: {}", e);
            }
        }
    }
    // --- End reference contig size computation ---

    // Write the results to the output file
    let mut output_file = File::create(output).unwrap_or_else(|e| {
        eprintln!("Error creating output file {}: {}", output, e);
        exit(1);
    });

    writeln!(output_file, "Contig\tESP099\tF11018\tF11023\tF20048\tF20089\tF34065\tF66014\tF66027\tA17").unwrap_or_else(|e| {
        eprintln!("Error writing to output file {}: {}", output, e);
        exit(1);
    });
    for (contig, sizes) in &contig_map {
        writeln!(output_file, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            contig,
            sizes[0], sizes[1], sizes[2], sizes[3],
            sizes[4], sizes[5], sizes[6], sizes[7], sizes[8]
        ).unwrap_or_else(|e| {
            eprintln!("Error writing to output file {}: {}", output, e);
            exit(1);
        });
    }
    println!("Results written to {}", output);
}