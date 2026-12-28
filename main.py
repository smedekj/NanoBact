import subprocess

from argument_processing import arguments_process
from preprocessing import statistics, trimming, filtering
from assembly_polishing import assembly, polishing
import sys

def main():
    """
    Run the selected NanoBact processing steps.

    Processing steps are executed in a predefined order:
    statistics, trimming, filtering, assembly and polishing.

    Each processing step uses the output of the previous
    applicable step as its input.
    """

    args = arguments_process(sys.argv)

    if args['whole_pipeline']:
        steps = {
            'statistics': False,
            'trimming': True,
            'filtering': True,
            'assembly': True,
            'polishing': True
        }
        print('Running the whole NanoBact pipeline')

    else:
        steps = {
            'statistics': args['statistics'],
            'trimming': args['trimming'],
            'filtering': args['filtering'],
            'assembly': args['assembly'],
            'polishing': args['polishing']
        }

    current_file = args['file']
    output_dir = args['output']
    organism = args['organism']
    expected_genome_length = args[('expected_genome_length')]

    if steps['trimming']:
        print('Trimming reads')
        trimming(current_file, output_dir)

        current_file = output_dir / 'sequence_trimmed.fastq.gz'
        print('='*70)

    if steps['filtering']:
        print('Filtering low quality reads')
        filtering(current_file, output_dir, expected_genome_length)

        current_file = output_dir / 'sequence_filtered.fastq.gz'
        print('=' * 70)

    if steps['statistics']:
        print('Gathering read statistics')
        statistics(current_file, output_dir)
        print('=' * 70)

    assembly_file = None

    if steps['assembly']:
        assembler = args['assembler']

        print(f'Assembling using {assembler}')
        assembly(current_file, assembler, expected_genome_length, output_dir, args['threads'])

        assembly_file = output_dir / 'assembly' / 'assembly.fasta'
        print('=' * 70)

    if steps['polishing']:
        print('Polishing using Medaka')
        polishing(current_file, assembly_file, output_dir, args['threads'])
        print('=' * 70)


if __name__ == '__main__':
    try:
        main()
    except ValueError as e:
        print(f'Error: {e}')
        sys.exit(1)
    except MemoryError:
        print(
            'Error: Insufficient memory available. '
            'The program could not allocate the required RAM.'
        )
        sys.exit(1)

    except subprocess.CalledProcessError as e:
        print(
            'Error: An external program failed. '
            'Insufficient RAM may be the cause. '
            f'Exit code: {e.returncode}'
        )
        sys.exit(1)