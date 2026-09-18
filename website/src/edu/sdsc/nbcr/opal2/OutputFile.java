package edu.sdsc.nbcr.opal2;

import java.nio.file.Path;

/**
 * One file found in a job's working directory after (or during) execution.
 *
 * @param name a path relative to the job's working directory
 * @param path the file's absolute path on disk
 */
public record OutputFile(String name, Path path) {
}
