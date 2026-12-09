#include <jni.h>

#include "factorization.h"

#include <string>

extern "C" JNIEXPORT jstring JNICALL
Java_dev_gnfs_library_GnfsNative_engineVersion(JNIEnv* env, jobject) {
    return env->NewStringUTF("0.1.0-dev");
}

extern "C" JNIEXPORT jstring JNICALL
Java_dev_gnfs_library_GnfsNative_findFactor(JNIEnv* env, jobject, jstring input) {
    if (input == nullptr) {
        env->ThrowNew(env->FindClass("java/lang/IllegalArgumentException"), "n must not be null");
        return nullptr;
    }
    const char* chars = env->GetStringUTFChars(input, nullptr);
    if (chars == nullptr) return nullptr;

    std::optional<gnfs::BigInteger> factor;
    try {
        factor = gnfs::findNontrivialFactor(gnfs::BigInteger(chars));
    } catch (const std::invalid_argument& error) {
        env->ReleaseStringUTFChars(input, chars);
        env->ThrowNew(env->FindClass("java/lang/IllegalArgumentException"), error.what());
        return nullptr;
    } catch (const std::exception& error) {
        env->ReleaseStringUTFChars(input, chars);
        env->ThrowNew(env->FindClass("java/lang/IllegalStateException"), error.what());
        return nullptr;
    }
    env->ReleaseStringUTFChars(input, chars);
    if (!factor) return nullptr;
    const std::string result = factor->toString();
    return env->NewStringUTF(result.c_str());
}
