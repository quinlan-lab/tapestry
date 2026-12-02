// Shared I/O helpers; scientific contracts remain in the entry-point workflows.

def requiredFile(value, option, context = 'pipeline') {
    if (!value) {
        error "Missing required ${context} argument: --${option} <path>"
    }
    def path = file(value, glob: false, checkIfExists: true)
    if (!java.nio.file.Files.isRegularFile(path)) {
        error "--${option} must be a file: ${path}"
    }
    return path
}


def findIndex(data, candidates) {
    def index = candidates.collect { name -> data.resolveSibling(name) }
        .find { path -> java.nio.file.Files.isRegularFile(path) }
    if (index != null) {
        return index
    }
    error "Missing index for ${data}. Expected one of: ${candidates.join(', ')}"
}


def shellQuote(value) {
    return "'" + value.toString().replace("'", "'\"'\"'") + "'"
}


def resolvedPath(baseDir, value) {
    def path = java.nio.file.Paths.get(value.toString())
    return (path.isAbsolute() ? path : baseDir.resolve(path)).normalize().toAbsolutePath()
}
