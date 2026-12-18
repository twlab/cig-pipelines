version development

import "../../structs/runenv.wdl"

task run_downsample_sam_output_fastq {
  input {
    File sam
    File? sai
    File? reference
    String coverage
    String fastq
    RunEnv runenv
  }

  String sam_bn = sub(basename(sam), "\\..*", "")
  String depth_summary = "~{sam_bn}.mosdepth.summary.txt"
  command <<<
    set -ex

    echo Running mosdepth to determine mean coverage...
    echo Desired coverage is ~{coverage}
    mosdepth -nx -t ~{runenv.cpu} \
      ~{if (defined(reference)) then "-f ~{reference}" else ""} \
      ~{sam_bn} \
      ~{sam}
    mean_coverage=$(awk '$1=="total" {print $4}' ~{depth_summary})
    echo "Mean coverage is ${mean_coverage}"
    fraction=$(awk -v meancov="${mean_coverage}" 'BEGIN {printf "%.2f", ~{coverage} / meancov}' | sed 's/^0\.//')
    echo "Fraction is ${fraction}"

    echo Downsampling ~{sam} ...
    samtools view -@ 4 -h \
      -s "37.${fraction}" \
      ~{if (defined(reference)) then "--reference ~{reference}" else ""} \
      ~{sam} \
    | samtools sort -@ 4 -N -O SAM \
    | samtools fastq -@ 4 -o ~{fastq}
    echo Done fastq is ~{fastq}
  >>>

  output {
    File fastq = "~{fastq}"
    File depth_summary = "~{depth_summary}"
  }

  runtime {
    docker: runenv.docker
    cpu: runenv.cpu
    memory: "~{runenv.memory} GB"
  }
}
