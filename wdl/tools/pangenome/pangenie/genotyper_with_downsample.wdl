version development

import "wdl/structs/runenv.wdl"
import "wdl/structs/task_spec.wdl"
import "wdl/tasks/samtools/fastq.wdl"
import "wdl/tasks/samtools/downsample.wdl"
import "wdl/tasks/pangenome/pangenie.wdl"

workflow pangenie_genotyper {
  input {
    String sample
    File sam
    File? sai
    File? reference
    File index
    String coverage
    TaskSpec downsample_spec
    TaskSpec pangenie_spec
  }

  RunEnv runenv_downsample = {
    "docker": downsample_spec.docker,
    "cpu": downsample_spec.cpu,
    "memory": downsample_spec.memory,
    "disks": 20,
  }

  RunEnv runenv_pangenie = {
    "docker": pangenie_spec.docker,
    "cpu": pangenie_spec.cpu,
    "memory": pangenie_spec.memory,
    "disks": 20,
  }

  call downsample.run_downsample_sam_output_fastq as downsample { input:
    sam=sam,
    sai=sai,
    reference=reference,
    coverage=coverage,
    fastq="${sample}.fastq",
    runenv=runenv_downsample,
  }

  call pangenie.run_genotyper { input:
    sample=sample,
    fastq=downsample.fastq,
    index=index,
    params=pangenie_spec.params,
    runenv=runenv_pangenie,
  }

  output {
    File fastq = downsample.fastq
    File depth_summary = downsample.depth_summary
    File vcf = run_genotyper.vcf
    File vcf_tbi = run_genotyper.vcf_tbi
    File histo = run_genotyper.histo
  }
}
