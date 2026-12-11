import groovy.json.JsonSlurper

import java.nio.file.Path

/**
 * Shared nf-test helper for MAGIC bundle manifests (PLAN.md 14.7 item 10).
 *
 * nf-test 0.9.5 puts the classes of `libDir` (root nf-test.config: "tests/lib") on the test
 * classpath, so every test under modules/magic/, subworkflows/magic/ and tests/scaffold/ can call:
 *
 *     assert MagicManifest.validate(process.out.bundle[0][1]) == []
 *     assert MagicManifest.validate(publishedCopy, true) == []   // --published: any directory name
 *     def manifest = MagicManifest.read(process.out.bundle[0][1])
 *
 * validate() runs tests/schemas/validate_manifest.py --json (resolved against the directory
 * nf-test was started from, the repository root) with the `python3` found on PATH, and returns
 * the validator's error lines. It never throws for an invalid bundle; a missing python3, a
 * validator exit status of 2 or unparsable output becomes a one-item list describing the problem.
 */
class MagicManifest {

    static final String VALIDATOR = 'tests/schemas/validate_manifest.py'

    /**
     * Error lines of validate_manifest.py for one bundle directory; empty means valid. With
     * published = true the validator runs with --published (E_DIRNAME not applied, for a bundle
     * copied under a pipeline's published folder name); every other rule applies.
     */
    static List<String> validate(Object bundleDir, boolean published = false) {
        String bundle = asPath(bundleDir)
        File validator = new File(System.getProperty('user.dir'), VALIDATOR)
        if (!validator.isFile()) {
            return ["MagicManifest: validator not found at ${validator} (run nf-test from the magic-modules root)".toString()]
        }
        String output
        int status
        try {
            List<String> command = ['python3', validator.absolutePath, '--json']
            if (published) {
                command << '--published'
            }
            command << bundle
            Process proc = new ProcessBuilder(command)
                .redirectErrorStream(true)
                .start()
            proc.outputStream.close()
            output = proc.inputStream.getText('UTF-8')   // read everything before waiting
            status = proc.waitFor()
        } catch (IOException e) {
            return ["MagicManifest: cannot run python3: ${e.message}".toString()]
        }
        if (status == 2) {
            return ["MagicManifest: validator usage or schema error (exit 2): ${output.trim()}".toString()]
        }
        def report
        try {
            report = new JsonSlurper().parseText(output)
        } catch (Exception e) {
            return ["MagicManifest: cannot parse validator output (exit ${status}): ${output.trim()}".toString()]
        }
        List<String> errors = []
        report.bundles.each { entry -> entry.errors.each { errors << it.toString() } }
        if (status != 0 && errors.isEmpty()) {
            errors << "MagicManifest: validator exited ${status} without listing errors".toString()
        }
        return errors
    }

    /** manifest.json of a bundle directory, parsed into a Map. */
    static Map read(Object bundleDir) {
        File manifest = new File(asPath(bundleDir), 'manifest.json')
        return (Map) new JsonSlurper().parse(manifest, 'UTF-8')
    }

    private static String asPath(Object bundleDir) {
        if (bundleDir instanceof Path) {
            return ((Path) bundleDir).toString()
        }
        if (bundleDir instanceof File) {
            return ((File) bundleDir).path
        }
        return bundleDir.toString()
    }
}
