#include <jni.h>

extern "C" JNIEXPORT jstring JNICALL
Java_dev_gnfs_library_GnfsNative_engineVersion(JNIEnv* env, jobject) {
    return env->NewStringUTF("0.1.0-dev");
}
