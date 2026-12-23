; Windows installer for fastdia (Inno Setup 6). Built by .github/workflows/release.yml:
;   iscc /DAppVersion=1.2.3 /DStageDir=<cmake --install prefix> /DOutDir=dist packaging\windows\fastdia.iss
; Per-user install (no administrator rights): a fastdia icon (Start menu and desktop) that opens the browser
; interface, a "fastdia command prompt" entry, and fastdia on the user's PATH. Unsigned: Windows SmartScreen shows "Windows protected
; your PC"; click "More info", then "Run anyway" (docs/install.md).

#ifndef AppVersion
  #define AppVersion "0.0.0"
#endif
#ifndef StageDir
  #define StageDir "..\..\stage"
#endif
#ifndef LicensePage
  #define LicensePage "..\THIRD-PARTY-TERMS.txt"
#endif
#ifndef OutDir
  #define OutDir "..\..\dist"
#endif

[Setup]
AppId={{6F1D9A52-3C1B-4E5A-9B7E-FA57D1A00001}
AppName=fastdia
AppVersion={#AppVersion}
AppPublisher=DeMarcoLab
AppPublisherURL=https://github.com/DeMarcoLab/fastdia
DefaultDirName={localappdata}\Programs\fastdia
DefaultGroupName=fastdia
DisableProgramGroupPage=yes
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=dialog
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
ChangesEnvironment=yes
; Must be accepted to install: Thermo's license for RawFileReader asks for that (packaging/THIRD-PARTY-TERMS.txt).
LicenseFile={#LicensePage}
OutputDir={#OutDir}
OutputBaseFilename=fastdia-{#AppVersion}-windows-x64-setup
Compression=lzma2
SolidCompression=yes
WizardStyle=modern
SetupIconFile=..\icons\fastdia.ico
UninstallDisplayIcon={app}\fastdia.ico
UninstallDisplayName=fastdia {#AppVersion}

[Files]
Source: "..\icons\fastdia.ico"; DestDir: "{app}"; Flags: ignoreversion
Source: "{#StageDir}\bin\fastdia.exe"; DestDir: "{app}\bin"; Flags: ignoreversion
Source: "{#StageDir}\share\*"; DestDir: "{app}\share"; Flags: ignoreversion recursesubdirs

[Icons]
; The fastdia icon: opens the browser interface, with no console window (pythonw.exe, --quiet). It stops with Quit
; on the page, or by itself a few minutes after the last browser tab is closed. Messages: %USERPROFILE%\.fastdia\gui.log
Name: "{group}\fastdia"; Filename: "{app}\share\fastdia\python\pythonw.exe"; \
  Parameters: "-I -B ""{app}\share\fastdia\tools\gui.py"" --packaged --quiet --fastdia ""{app}\bin\fastdia.exe"""; \
  WorkingDir: "{userdocs}"; IconFilename: "{app}\fastdia.ico"; Comment: "Open fastdia in your browser"
Name: "{autodesktop}\fastdia"; Filename: "{app}\share\fastdia\python\pythonw.exe"; \
  Parameters: "-I -B ""{app}\share\fastdia\tools\gui.py"" --packaged --quiet --fastdia ""{app}\bin\fastdia.exe"""; \
  WorkingDir: "{userdocs}"; IconFilename: "{app}\fastdia.ico"; Comment: "Open fastdia in your browser"; Tasks: desktopicon
Name: "{group}\fastdia command prompt"; Filename: "{cmd}"; Parameters: "/K ""{app}\bin\fastdia.exe"" help"; WorkingDir: "{userdocs}"; IconFilename: "{app}\fastdia.ico"
Name: "{group}\fastdia documentation"; Filename: "https://github.com/DeMarcoLab/fastdia/blob/main/docs/getting-started.md"
Name: "{group}\Uninstall fastdia"; Filename: "{uninstallexe}"

[Tasks]
Name: desktopicon; Description: "Put a fastdia icon on the desktop"
Name: addtopath; Description: "Add fastdia to PATH (lets you type fastdia in any terminal)"

[Registry]
; User PATH when installed per user, system PATH when the user chose "install for all users".
Root: HKCU; Subkey: "Environment"; ValueType: expandsz; ValueName: "Path"; ValueData: "{olddata};{app}\bin"; \
  Check: (not IsAdminInstallMode) and NeedsAddPath(ExpandConstant('{app}\bin')); Tasks: addtopath
Root: HKLM; Subkey: "SYSTEM\CurrentControlSet\Control\Session Manager\Environment"; ValueType: expandsz; \
  ValueName: "Path"; ValueData: "{olddata};{app}\bin"; \
  Check: IsAdminInstallMode and NeedsAddPath(ExpandConstant('{app}\bin')); Tasks: addtopath

[Run]
Filename: "{app}\share\fastdia\python\pythonw.exe"; \
  Parameters: "-I -B ""{app}\share\fastdia\tools\gui.py"" --packaged --quiet --fastdia ""{app}\bin\fastdia.exe"""; \
  WorkingDir: "{userdocs}"; Description: "Open fastdia now"; Flags: postinstall nowait skipifsilent

[UninstallDelete]
Type: filesandordirs; Name: "{app}\share"

[Code]
function PathKey(): String;
begin
  if IsAdminInstallMode then
    Result := 'SYSTEM\CurrentControlSet\Control\Session Manager\Environment'
  else
    Result := 'Environment';
end;

function PathRoot(): Integer;
begin
  if IsAdminInstallMode then Result := HKEY_LOCAL_MACHINE else Result := HKEY_CURRENT_USER;
end;

function NeedsAddPath(Dir: String): Boolean;
var
  Paths: String;
begin
  if not RegQueryStringValue(PathRoot(), PathKey(), 'Path', Paths) then
  begin
    Result := True;
    exit;
  end;
  Result := Pos(';' + Uppercase(Dir) + ';', ';' + Uppercase(Paths) + ';') = 0;
end;

// Remove {app}\bin from PATH again on uninstall.
procedure CurUninstallStepChanged(CurUninstallStep: TUninstallStep);
var
  Paths, Dir: String;
  P: Integer;
begin
  if CurUninstallStep <> usPostUninstall then exit;
  if not RegQueryStringValue(PathRoot(), PathKey(), 'Path', Paths) then exit;
  Dir := ExpandConstant('{app}\bin');
  P := Pos(';' + Uppercase(Dir), Uppercase(Paths));
  if P > 0 then
  begin
    Delete(Paths, P, Length(Dir) + 1);
    RegWriteExpandStringValue(PathRoot(), PathKey(), 'Path', Paths);
  end;
end;
