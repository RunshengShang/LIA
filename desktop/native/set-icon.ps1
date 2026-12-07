param(
    [Parameter(Mandatory)][string]$Executable,
    [Parameter(Mandatory)][string]$Icon
)

$ErrorActionPreference = 'Stop'
$Executable = (Resolve-Path -LiteralPath $Executable).Path
$Icon = (Resolve-Path -LiteralPath $Icon).Path

if (-not ('LiaIconResource' -as [type])) {
    Add-Type -TypeDefinition @'
using System;
using System.ComponentModel;
using System.IO;
using System.Runtime.InteropServices;

public static class LiaIconResource {
    [DllImport("kernel32.dll", CharSet = CharSet.Unicode, SetLastError = true)]
    static extern IntPtr BeginUpdateResource(string name, bool deleteExisting);

    [DllImport("kernel32.dll", CharSet = CharSet.Unicode, SetLastError = true)]
    static extern bool UpdateResource(IntPtr update, IntPtr type, IntPtr name, ushort language, byte[] data, int length);

    [DllImport("kernel32.dll", CharSet = CharSet.Unicode, SetLastError = true)]
    static extern bool EndUpdateResource(IntPtr update, bool discard);

    public static void Set(string executable, string icon) {
        const int iconType = 3;
        const int iconGroupType = 14;
        // Electron's Windows executable uses icon group 1, language en-US.
        const ushort language = 0x0409;
        byte[] source = File.ReadAllBytes(icon);
        using (var input = new BinaryReader(new MemoryStream(source)))
        using (var group = new BinaryWriter(new MemoryStream())) {
            if (input.ReadUInt16() != 0 || input.ReadUInt16() != 1)
                throw new InvalidDataException("Expected a Windows ICO header.");
            ushort count = input.ReadUInt16();
            if (count == 0 || count > 100)
                throw new InvalidDataException("Unexpected number of Windows icon sizes.");
            group.Write((ushort)0);
            group.Write((ushort)1);
            group.Write(count);

            IntPtr update = BeginUpdateResource(executable, false);
            if (update == IntPtr.Zero) throw new Win32Exception();
            bool ready = false;
            try {
                for (int index = 0; index < count; index++) {
                    byte[] entry = input.ReadBytes(12);
                    int length = BitConverter.ToInt32(entry, 8);
                    int offset = input.ReadInt32();
                    if (offset < 6 + count * 16 || length <= 0 || (long)offset + length > source.Length)
                        throw new InvalidDataException("Icon image lies outside the ICO file.");
                    byte[] data = new byte[length];
                    Buffer.BlockCopy(source, offset, data, 0, length);
                    ushort id = (ushort)(101 + index);
                    if (!UpdateResource(update, (IntPtr)iconType, (IntPtr)id, language, data, length))
                        throw new Win32Exception();
                    group.Write(entry);
                    group.Write(id);
                }
                byte[] directory = ((MemoryStream)group.BaseStream).ToArray();
                if (!UpdateResource(update, (IntPtr)iconGroupType, (IntPtr)1, language, directory, directory.Length))
                    throw new Win32Exception();
                ready = true;
            } finally {
                if (!EndUpdateResource(update, !ready) && ready) throw new Win32Exception();
            }
        }
    }
}
'@
}

[LiaIconResource]::Set($Executable, $Icon)
