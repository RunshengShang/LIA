#pragma once
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <bcrypt.h>

namespace windows_runtime {
struct Handle {
    HANDLE value;
    Handle(HANDLE handle) : value(handle) {
    }
    Handle(const Handle&) = delete;
    ~Handle() {
        if (value && value != INVALID_HANDLE_VALUE)
            CloseHandle(value);
    }
};

[[noreturn]] inline void fail(const char* operation) {
    throw std::system_error(static_cast<int>(GetLastError()), std::system_category(), operation);
}

inline std::filesystem::path executable() {
    std::wstring path(32768, L'\0');
    const auto length = GetModuleFileNameW(nullptr, path.data(), static_cast<DWORD>(path.size()));
    if (!length || length == path.size())
        fail("Read executable path");
    path.resize(length);
    return path;
}

inline std::wstring quoted(const std::wstring& input) {
    std::wstring result = L"\"";
    size_t slashes = 0;
    for (wchar_t c : input) {
        if (c == L'\\') {
            ++slashes;
            continue;
        }
        result.append(c == L'"' ? 2 * slashes + 1 : slashes, L'\\');
        result += c;
        slashes = 0;
    }
    result.append(2 * slashes, L'\\');
    return result + L'"';
}

inline void execute(const std::vector<std::string>& command, const std::filesystem::path& capture) {
    namespace fs = std::filesystem;
    std::wstring args;
    for (const auto& argument : command) {
        if (!args.empty())
            args += L' ';
        args += quoted(fs::u8path(argument).wstring());
    }
    SECURITY_ATTRIBUTES inherit{sizeof(SECURITY_ATTRIBUTES), nullptr, TRUE};
    Handle output(capture.empty()
                      ? nullptr
                      : CreateFileW(capture.c_str(), GENERIC_WRITE, FILE_SHARE_READ, &inherit,
                                    CREATE_NEW, FILE_ATTRIBUTE_NORMAL, nullptr));
    if (output.value == INVALID_HANDLE_VALUE)
        fail("Open a stage receipt");
    STARTUPINFOW startup{};
    startup.cb = sizeof(startup);
    startup.dwFlags = STARTF_USESTDHANDLES;
    startup.hStdInput = GetStdHandle(STD_INPUT_HANDLE);
    startup.hStdOutput = output.value ? output.value : GetStdHandle(STD_OUTPUT_HANDLE);
    startup.hStdError = GetStdHandle(STD_ERROR_HANDLE);
    PROCESS_INFORMATION child{};
    const auto application = fs::u8path(command.front());
    if (!CreateProcessW(application.c_str(), args.data(), nullptr, nullptr, TRUE, CREATE_NO_WINDOW,
                        nullptr, nullptr, &startup, &child))
        fail("Create a stage process");
    Handle process(child.hProcess), thread(child.hThread);
    if (WaitForSingleObject(process.value, INFINITE) != WAIT_OBJECT_0)
        fail("Wait for stage process");
    DWORD status = 0;
    if (!GetExitCodeProcess(process.value, &status))
        fail("Read stage exit status");
    if (status)
        throw std::runtime_error(command.front() + " exited with status " + std::to_string(status));
}

inline std::filesystem::path scratch_path(const std::filesystem::path& parent) {
    for (int attempt = 0; attempt < 32; ++attempt) {
        std::array<unsigned char, 16> nonce{};
        if (BCryptGenRandom(nullptr, nonce.data(), static_cast<ULONG>(nonce.size()),
                            BCRYPT_USE_SYSTEM_PREFERRED_RNG) < 0)
            throw std::runtime_error("Cannot create a staging folder nonce");
        std::ostringstream suffix;
        for (auto byte : nonce)
            suffix << std::hex << std::setw(2) << std::setfill('0') << static_cast<unsigned>(byte);
        auto path = parent / (".raw-synteny-" + suffix.str());
        if (std::filesystem::create_directory(path))
            return path;
    }
    throw std::runtime_error("Cannot create a staging directory");
}

struct Sha256 {
    BCRYPT_ALG_HANDLE algorithm{};
    BCRYPT_HASH_HANDLE hash{};
    ~Sha256() {
        if (hash)
            BCryptDestroyHash(hash);
        if (algorithm)
            BCryptCloseAlgorithmProvider(algorithm, 0);
    }
    void start() {
        if (BCryptOpenAlgorithmProvider(&algorithm, BCRYPT_SHA256_ALGORITHM, nullptr, 0) < 0 ||
            BCryptCreateHash(algorithm, &hash, nullptr, 0, nullptr, 0, 0) < 0)
            throw std::runtime_error("Cannot initialize SHA-256");
    }
    void update(char* data, size_t bytes) {
        if (BCryptHashData(hash, reinterpret_cast<PUCHAR>(data), static_cast<ULONG>(bytes), 0) < 0)
            throw std::runtime_error("Cannot update SHA-256");
    }
    void finish(std::array<unsigned char, 32>& digest) {
        if (BCryptFinishHash(hash, digest.data(), static_cast<ULONG>(digest.size()), 0) < 0)
            throw std::runtime_error("Cannot finalize SHA-256");
    }
};
}  // namespace windows_runtime
