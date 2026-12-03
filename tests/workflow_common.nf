nextflow.enable.dsl = 2

include { requiredFile; findIndex; shellQuote; resolvedPath } from '../workflows/common'
include { requiredInputPath } from '../workflows/pedigree'
include { indexedBam } from '../workflows/trio'


process CHECK_SHELL_ARGUMENT {
    input:
    val value

    output:
    stdout

    script:
    """
    python3 -c 'import sys; print(sys.argv[1], end="")' ${shellQuote(value)}
    """
}


def rootCause(failure) {
    return failure.cause == null ? failure : rootCause(failure.cause)
}


workflow {
    def root = java.nio.file.Files.createTempDirectory('tapestry-common-')
    workflow.onComplete = {
        root.toFile().deleteDir()
    }

    // Literal glob characters and spaces are valid input filenames.
    def bam = root.resolve('sample [1].bam')
    def bai = root.resolve('sample [1].bam.bai')
    def csi = root.resolve('sample [1].bam.csi')
    [bam, bai, csi].each { path -> java.nio.file.Files.writeString(path, 'fixture') }
    assert requiredFile(bam.toString(), 'child-bam') == bam
    assert requiredInputPath([ped: bam.toString()], 'ped') == bam.toString()
    assert indexedBam(bam.toString(), 'child-bam') == [bam, bai]
    // Check the caller's index preference with CSI listed first.
    assert findIndex(bam, [csi.fileName.toString(), bai.fileName.toString()]) == csi
    assert resolvedPath(root, 'sub/../sample [1].bam') == bam
    assert resolvedPath(root, bam.toString()) == bam

    def rejectedDirectory = false
    try {
        requiredFile(root.toString(), 'ped')
    }
    catch (Exception failure) {
        // Included Nextflow functions wrap errors in reflection exceptions.
        assert rootCause(failure).message.contains('--ped must be a file:')
        rejectedDirectory = true
    }
    assert rejectedDirectory

    // Exercise the generated shell, including substitutions and embedded quotes.
    def argument = 'spaces \' " $HOME `printf expanded`\nsecond line'
    CHECK_SHELL_ARGUMENT(argument)
    CHECK_SHELL_ARGUMENT.out.view { actual ->
        assert actual == argument
        'PASS: shared workflow file, index, path, and shell argument handling'
    }
}
