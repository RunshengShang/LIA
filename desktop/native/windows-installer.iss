#ifndef PayloadDir
  #error "Set PayloadDir to the staged LIA-Windows-x64 directory."
#endif
#ifndef ReleaseDir
  #error "Set ReleaseDir to the installer output directory."
#endif

[Setup]
AppId={{42EE61D5-982D-4280-A99A-C276A1E9F2F9}
AppName=LIA
AppVersion=1.0.0
AppPublisher=LIA
VersionInfoVersion=1.0.0.0
DefaultDirName={localappdata}\Programs\LIA
DefaultGroupName=LIA
DisableProgramGroupPage=yes
PrivilegesRequired=lowest
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
MinVersion=10.0.19045
OutputDir={#ReleaseDir}
OutputBaseFilename=LIA-1.0.0-Desktop-Windows-x64-Setup
Compression=lzma2/fast
SolidCompression=yes
SetupIconFile=..\ui\assets\lia.ico
UninstallDisplayIcon={app}\LIA.exe
WizardStyle=modern
CloseApplications=yes
RestartApplications=no

[Languages]
Name: "english"; MessagesFile: "compiler:Default.isl"

[InstallDelete]
Type: files; Name: "{app}\resources\app\downstream-wsl.py"

[Files]
Source: "{#PayloadDir}\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs

[Icons]
Name: "{group}\LIA"; Filename: "{app}\LIA.exe"

[Run]
Filename: "{app}\LIA.exe"; Description: "Launch LIA"; Flags: nowait postinstall skipifsilent
