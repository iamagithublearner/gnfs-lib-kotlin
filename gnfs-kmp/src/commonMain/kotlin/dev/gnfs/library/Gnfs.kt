package dev.gnfs.library

/** Entry point for the General Number Field Sieve library. */
public object Gnfs {
    /** Returns the native engine version, primarily for diagnostics. */
    public fun engineVersion(): String = platformEngineVersion()
}

internal expect fun platformEngineVersion(): String
