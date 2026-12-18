import org.jetbrains.intellij.platform.gradle.IntelliJPlatformType
import org.jetbrains.intellij.platform.gradle.TestFrameworkType
import org.jetbrains.intellij.platform.gradle.models.ProductRelease
plugins {
    java
    id("org.jetbrains.intellij.platform") version "2.20.1"
}
group = "lab.molecules"
version = "0.1.1"
repositories { mavenCentral(); intellijPlatform { defaultRepositories() } }
dependencies {
    intellijPlatform {
        intellijIdeaCommunity("2025.2")
        testFramework(TestFrameworkType.Platform)
        pluginVerifier()
    }
    testImplementation("junit:junit:4.13.2")
    testImplementation("org.opentest4j:opentest4j:1.3.0")
}
java { toolchain { languageVersion = JavaLanguageVersion.of(21) } }
intellijPlatform {
    buildSearchableOptions = false
    pluginConfiguration { ideaVersion { sinceBuild = "252"; untilBuild = provider { null } } }
    // the oldest supported IDE is the one we build with; this adds the newest PyCharm, where most users will be
    pluginVerification { ides { select { types = listOf(IntelliJPlatformType.PyCharm); channels = listOf(ProductRelease.Channel.RELEASE); sinceBuild = "262"; untilBuild = "262.*" } } }
}
// headless: no window, and Ctrl+C in a test must never reach the clipboard of the person at this PC; only drawing (GV_SHOTS, with --tests "*ShotTest") needs the icons
tasks.test { systemProperty("java.awt.headless", System.getenv("GV_SHOTS") == null); testLogging { events("passed", "failed", "skipped"); exceptionFormat = org.gradle.api.tasks.testing.logging.TestExceptionFormat.FULL } }
