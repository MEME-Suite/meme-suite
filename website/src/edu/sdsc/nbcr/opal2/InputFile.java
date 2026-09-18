package edu.sdsc.nbcr.opal2;

import java.io.IOException;
import java.io.InputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;

/**
 * A file to stage into a job's working directory before launch. Replaces the old
 * SOAP {@code InputFileType}, which could carry raw bytes, a URL, or a SOAP
 * attachment; an in-process caller can just hand over bytes, a stream, or a path
 * directly, so there is no more attachment/URL-fetch machinery.
 */
public final class InputFile {

    private enum Kind { BYTES, STREAM, PATH }

    private final String name;
    private final Kind kind;
    private final byte[] bytes;
    private final InputStream stream;
    private final Path path;

    private InputFile(String name, Kind kind, byte[] bytes, InputStream stream, Path path) {
        this.name = name;
        this.kind = kind;
        this.bytes = bytes;
        this.stream = stream;
        this.path = path;
    }

    public static InputFile ofBytes(String name, byte[] bytes) {
        return new InputFile(name, Kind.BYTES, bytes, null, null);
    }

    public static InputFile ofStream(String name, InputStream stream) {
        return new InputFile(name, Kind.STREAM, null, stream, null);
    }

    public static InputFile ofPath(String name, Path path) {
        return new InputFile(name, Kind.PATH, null, null, path);
    }

    public String name() {
        return name;
    }

    /**
     * Writes this file's contents to {@code target}, consuming and closing any
     * underlying stream.
     */
    void writeTo(Path target) throws IOException {
        switch (kind) {
            case BYTES -> Files.write(target, bytes);
            case STREAM -> {
                try (InputStream in = stream) {
                    Files.copy(in, target, StandardCopyOption.REPLACE_EXISTING);
                }
            }
            case PATH -> Files.copy(path, target, StandardCopyOption.REPLACE_EXISTING);
        }
    }
}
