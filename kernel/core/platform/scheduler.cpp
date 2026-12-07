#ifndef _WIN32_WINNT
#define _WIN32_WINNT 0x0A00
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <algorithm>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

struct Handle {
    HANDLE value;
    ~Handle() {
        if (value)
            CloseHandle(value);
    }
};

int topology() {
    ULONG size = 0;
    GetSystemCpuSetInformation(nullptr, 0, &size, GetCurrentProcess(), 0);
    std::vector<unsigned char> buffer(size);
    if (!size ||
        !GetSystemCpuSetInformation(reinterpret_cast<PSYSTEM_CPU_SET_INFORMATION>(buffer.data()),
                                    size, &size, GetCurrentProcess(), 0))
        return 1;
    std::map<std::pair<unsigned, unsigned>, std::vector<SYSTEM_CPU_SET_INFORMATION>> cores;
    for (ULONG offset = 0; offset < size;) {
        const auto* item =
            reinterpret_cast<const SYSTEM_CPU_SET_INFORMATION*>(buffer.data() + offset);
        if (!item->Size || offset + item->Size > size)
            return 1;
        if (item->Type == CpuSetInformation &&
            (!item->CpuSet.Allocated || item->CpuSet.AllocatedToTargetProcess)) {
            cores[{item->CpuSet.Group, item->CpuSet.CoreIndex}].push_back(*item);
        }
        offset += item->Size;
    }
    std::cout << "[";
    bool first = true;
    for (auto& [core, members] : cores) {
        std::sort(members.begin(), members.end(), [](auto a, auto b) {
            return a.CpuSet.LogicalProcessorIndex < b.CpuSet.LogicalProcessorIndex;
        });
        if (!first)
            std::cout << ",";
        first = false;
        std::cout << "{\"id\":\"" << core.first << ":" << core.second
                  << "\",\"group\":" << core.first << ",\"core\":" << core.second
                  << ",\"threads\":[";
        bool start = true;
        for (const auto& item : members) {
            if (!start)
                std::cout << ",";
            start = false;
            std::cout << "{\"id\":" << item.CpuSet.Id
                      << ",\"logical\":" << unsigned(item.CpuSet.LogicalProcessorIndex) << "}";
        }
        std::cout << "]}";
    }
    std::cout << "]\n";
    return 0;
}

std::wstring quote(const std::wstring& arg) {
    std::wstring result = L"\"";
    size_t backslashes = 0;
    for (wchar_t ch : arg) {
        if (ch == L'\\') {
            ++backslashes;
            continue;
        }
        result.append(ch == L'"' ? 2 * backslashes + 1 : backslashes, L'\\');
        result += ch;
        backslashes = 0;
    }
    result.append(2 * backslashes, L'\\');
    return result + L"\"";
}

int run(int argc, wchar_t** argv) {
    auto error = [](const char* action) {
        std::cerr << action << ": Windows error " << GetLastError() << "\n";
        return 2;
    };
    std::wistringstream cpu_list(argv[2]);
    std::vector<ULONG> cpus;
    for (std::wstring word; std::getline(cpu_list, word, L',');)
        cpus.push_back(std::stoul(word));
    if (cpus.empty() || cpus.size() > 64)
        return 2;
    std::wstring cmd;
    for (int i = 3; i < argc; ++i) {
        if (!cmd.empty())
            cmd += L' ';
        cmd += quote(argv[i]);
    }
    Handle job{CreateJobObjectW(nullptr, nullptr)};
    JOBOBJECT_EXTENDED_LIMIT_INFORMATION limits{};
    limits.BasicLimitInformation.LimitFlags = JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE;
    if (!job.value || !SetInformationJobObject(job.value, JobObjectExtendedLimitInformation,
                                               &limits, sizeof(limits)))
        return error("Create Windows job");
    STARTUPINFOW startup{};
    startup.cb = sizeof(startup);
    startup.dwFlags = STARTF_USESTDHANDLES;
    startup.hStdInput = GetStdHandle(STD_INPUT_HANDLE);
    startup.hStdOutput = GetStdHandle(STD_OUTPUT_HANDLE);
    startup.hStdError = GetStdHandle(STD_ERROR_HANDLE);
    PROCESS_INFORMATION child{};
    if (!CreateProcessW(argv[3], cmd.data(), nullptr, nullptr, TRUE,
                        CREATE_SUSPENDED | CREATE_NO_WINDOW, nullptr, nullptr, &startup, &child))
        return error("Launch kernel");
    Handle process{child.hProcess}, thread{child.hThread};
    if (!AssignProcessToJobObject(job.value, process.value) ||
        !SetProcessDefaultCpuSets(process.value, cpus.data(), static_cast<ULONG>(cpus.size())) ||
        ResumeThread(thread.value) == DWORD(-1)) {
        const auto result = error("Apply CPU selection");
        TerminateProcess(process.value, 2);
        return result;
    }
    if (WaitForSingleObject(process.value, INFINITE) != WAIT_OBJECT_0)
        return error("Wait for kernel");
    DWORD status = 0;
    return GetExitCodeProcess(process.value, &status) ? static_cast<int>(status)
                                                      : error("Read kernel status");
}

int wmain(int argc, wchar_t** argv) {
    try {
        if (argc == 2 && std::wstring(argv[1]) == L"topology")
            return topology();
        if (argc >= 4 && std::wstring(argv[1]) == L"run")
            return run(argc, argv);
    } catch (const std::exception& error) {
        std::cerr << error.what() << "\n";
    }
    return 2;
}
