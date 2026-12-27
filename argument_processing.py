import gzip
import os
import shutil
import sys
from math import ceil
from pathlib import Path
import pandas as pd



def arguments_process(commands):
    '''
    Processes commands from command line and saves them.

    :param Commands: commands from command line (list)
    :return: Dictionary of arguments
    '''

    arguments = {
        'whole_pipeline': False,
        'file': None,
        'output': None,
        'threads': None,
        'organism': None,
        'expected_genome_lenght': 0,
        'statistics': False,
        'trimming': False,
        'filtering': False,
        'assembly': False,
        'assembler': None,
        'polishing': False
    }

    i = 1

    while i < len(commands):
        arg = commands[i]
        if arg in ['-h', '--help']:
            help_text = """
            NanoBact - Tool for routine processing of nanopore data from bacterial isolates

            Usage:
                NanoBact -i <input> [options]

            Description:
                NanoBact is an automated pipeline for bacterial genome analysis.
                By default, all processing steps are executed.
                Pipeline: trimming -> filtering -> assembly -> polishing
                All output files are saved into output directory, which is created automatically.

            Required arguments:
                -i, --input         Input FASTQ file or directory containing FASTQ files.

            Optional arguments:
                -h, --help          Display this help message.
                -o, --output        Specify the output directory (default: output; created if it does not exist).
                -org, --organism    Specify the bacterial organism (default: klebsiella pneumoniae).

            Pipeline steps:
                -th, --threads      Number of threads used, Default: Available/2
                -s, --statistics    Calculate read statistics.
                -t, --trimming      Trim adapters.
                -f, --filtering     Filter low-quality reads.
                -a, --assembly      Perform genome assembly. Optionally specify assembler (flye or raven). Default: flye.
                -p, --polishing     Polishes assembled genome. Works only with assembly.

            Examples:
                nanobact -i sample.fastq.gz
                    Run the complete pipeline.

                nanobact -i sample.fastq.gz -a (raven)
                    Run only genome assembly (using raven).

                nanobact -i sample.fastq.gz -f -s
                    Run filtering and calculate statistics.

            For more information, visit the NanoBact documentation.
            Github: https://github.com/smedekj/NanoBact
            """
            print(help_text)
            sys.exit(0)



        elif arg in ['-i','--input']:

            if arguments['file'] is not None:
                raise ValueError('Input was specified more than once')

            if i + 1 >= len(commands) or commands[i+1].startswith('-'):
                raise ValueError(f"Missing value for {arg}")


            input_path = Path(commands[i+1])

            if input_path.is_file():
                if not is_fastq(input_path):
                    raise ValueError(f'Not a fastq file: {input_path}')
                output_path = input_path

            elif input_path.is_dir():

                fastq_files = []
                for file in sorted(input_path.iterdir()):
                    if file.is_file() and is_fastq(file):
                        if file.name == 'merged.fastq.gz':
                            continue
                        fastq_files.append(file)

                if not fastq_files:
                    raise ValueError(f'No fastq files found in {input_path}')

                merged_fastq = input_path / 'merged.fastq.gz'

                with gzip.open(merged_fastq,'wb') as output_file:
                    for fastq in fastq_files:
                        if fastq.name.endswith('.gz'):
                            with gzip.open(fastq, 'rb') as infile:
                                shutil.copyfileobj(infile, output_file)
                        else:
                            with open(fastq, 'rb') as infile:
                                shutil.copyfileobj(infile, output_file)

                output_path = merged_fastq

            else:
                raise ValueError(f'Input path does not exist: {input_path}')

            arguments['file'] = output_path
            i += 2


        elif arg in ['-o','--output']:
            if arguments['output'] is not None:
                raise ValueError('Output was specified more than once')

            if i + 1 >= len(commands) or commands[i+1].startswith('-'):
                raise ValueError(f"Missing value for {arg}")

            output_path = Path(commands[i + 1])

            if output_path.exists() and not output_path.is_dir():
                raise ValueError(f'Output path {output_path} is not a directory')

            output_path.mkdir(parents=True, exist_ok=True)

            arguments['output'] = output_path
            i += 2


        elif arg in ['-th','--threads']:
            if arguments['threads'] is not None:
                raise ValueError('Threads was specified more than once')

            if i + 1 >= len(commands) or commands[i+1].startswith('-'):
                raise ValueError(f"Missing value for {arg}")

            try:
                threads = int(commands[i + 1])
            except ValueError:
                raise ValueError('Threads must be an integer')

            max_threads = (
                len(os.sched_getaffinity(0))
                if hasattr(os, 'sched_getaffinity')
                else (os.cpu_count() or 1)
            )

            if threads < 1:
                raise ValueError('Threads must be at least 1')

            if threads > max_threads:
                raise ValueError(f'Requested more threads than available ({max_threads})')

            arguments['threads'] = threads
            i += 2


        elif arg in ['-org','--organism']:
            if arguments['organism'] is not None:
                raise ValueError('Organism was specified more than once')

            if i + 1 >= len(commands) or commands[i + 1].startswith('-'):
                raise ValueError(f"Missing value for {arg}")

            organism_parts = []
            j = i + 1

            while j < len(commands) and not commands[j].startswith('-'):
                organism_parts.append(commands[j])
                j += 1

            organism = (' '.join(organism_parts)).lower()
            arguments['organism'] = organism
            i = j


            organisms = pd.read_csv('organisms.csv')

            matches = organisms[
                organisms['name'].str.contains(
                    organism,
                    case=False,
                    na=False,
                    regex=False
                )
            ]

            if matches.empty:
                raise ValueError(f'Organism "{organism}" was not found in the database')

            elif len(matches) > 1:
                print('Multiple organisms found:')
                print(matches[['name', 'expected_length']].to_string(index=False))
                raise ValueError('Please specify a more specific organism name')

            else:
                arguments['expected_genome_lenght'] = int(matches.iloc[0]['expected_length'])


        elif arg in ['-s','--statistics']:
            if arguments['statistics'] is True:
                raise ValueError('Statistics was specified more than once')

            arguments['statistics'] = True

            i += 1

        elif arg in ['-t','--trimming']:
            if arguments['trimming'] is True:
                raise ValueError('Trimming was specified more than once')

            arguments['trimming'] = True

            i += 1

        elif arg in ['-f','--filtering']:
            if arguments['filtering'] is True:
                raise ValueError('Filtering was specified more than once')

            arguments['filtering'] = True

            i += 1

        elif arg in ['-a','--assembly']:
            if arguments['assembly'] is True:
                raise ValueError('Assembly was specified more than once')

            arguments['assembly'] = True
            assemblers = ['flye', 'raven']

            if i + 1 >= len(commands) or commands[i+1].startswith('-'):
                arguments['assembler'] = 'flye'

                i += 1

            else:
                assembler = commands[i + 1]

                if assembler.lower() in assemblers:
                    arguments['assembler'] = assembler.lower()
                    i += 2
                else:
                    raise ValueError(f'Assembler "{assembler}" does not exist. Choose from: {assemblers}')

        elif arg in ['-p', '--polishing']:
            if arguments['polishing'] is True:
                raise ValueError('Polishing was specified more than once')

            arguments['polishing'] = True

            i += 1


        else:
            raise ValueError(f'Unknown argument: {arg}')

    if arguments['file'] is None:
        raise ValueError('Input file is required')

    if arguments['polishing'] and not arguments['assembly']:
        raise ValueError('Polishing works only with assembly')

    steps = ['statistics', 'trimming', 'filtering', 'assembly', 'polishing']

    if not any(arguments[step] for step in steps):
        for step in steps:
            arguments[step] = True
        arguments['assembler'] = 'flye'
        arguments['whole_pipeline'] = True

    if arguments['threads'] is None:
        max_threads = (
            len(os.sched_getaffinity(0))
            if hasattr(os, 'sched_getaffinity')
            else (os.cpu_count() or 1)
        )
        arguments['threads'] = max(1, ceil(max_threads/2))

    if arguments['output'] is None:
        output_dir = Path('output')
        output_dir.mkdir(parents=True, exist_ok=True)

        arguments['output'] = output_dir

    if arguments['organism'] is None:
        arguments['organism'] = 'klebsiella pneumoniae'
        arguments['expected_genome_lenght'] = 5600000

    return arguments



def is_fastq(file):
    '''
    Controls if file ends with a FASTQ suffix.

    :param file: file name (str)
    :return: bool
    '''
    suffixes = [suffix.lower() for suffix in file.suffixes]
    return (
        suffixes[-1:] == ['.fastq']
        or suffixes[-1:] == ['.fq']
        or suffixes[-2:] == ['.fastq', '.gz']
        or suffixes[-2:] == ['.fq', '.gz']
    )
