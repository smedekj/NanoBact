import subprocess
import shutil


def assembly(file, assembler, expected_genome_lenght, output, threads):
    """
    Perform de novo genome assembly using the selected assembler.

    Supports Flye and Raven assemblers.

    :param file: Path to the input file containing sequencing reads.
    :param assembler: Name of the assembler ('flye' or 'raven').
    :param output: Path to the main output directory.
    :param threads: Number of CPU threads to use.
    :return: None. Saves the assembled genome as assembly/assembly.fasta.
    """

    output = output / 'assembly'

    if output.exists():
        shutil.rmtree(output)

    output.mkdir(parents=True)

    if assembler == 'flye':
        flye_logs = output / 'flye_logs'
        subprocess.run(['flye', '--nano-hq', file, '--out-dir', flye_logs, '--threads', str(threads), '-i', '2', '--asm-coverage', '100', '--genome-size', str(expected_genome_lenght)],
            check=True
        )

        assembly_file = output / 'assembly.fasta'
        shutil.move(flye_logs / 'assembly.fasta', assembly_file)


    elif assembler == 'raven':
        with open(output / 'assembly.fasta','w') as fasta:
            subprocess.run(['raven', file, '--threads', str(threads)],
                stdout=fasta, check=True
            )
        print(f"\nAssembly saved to {output / 'assembly.fasta'}\n")



def polishing(file, assembly, output, threads):
    """
    Polish a genome assembly using Medaka.

    Uses the original reads and the assembly FASTA file.

    :param file: Path to the original input file.
    :param assembly: Path to the assembly FASTA file.
    :param output: Path to the main output directory.
    :param threads: Number of CPU threads to use.
    :return: None. Saves the polished assembly and intermediate files
             in the polishing directory.
    """

    output = output / 'polishing'

    if output.exists():
        shutil.rmtree(output)

    output.mkdir(parents=True)

    command = ['medaka_consensus', '-i', file, '-d', assembly, '-o', output, '-t', str(threads), '--bacteria']

    try:
        subprocess.run(command, check=True)

    except subprocess.CalledProcessError:
        print(
            'WARNING: Automatic bacterial model selection failed. '
            'Retrying with the fallback model.'
        )

        fallback_model = 'r1041_e82_400bps_sup_v5.2.0'

        command = ['medaka_consensus', '-i', file, '-d', assembly, '-o', output, '-t', str(threads), '-m', fallback_model]

        subprocess.run(command, check=True)