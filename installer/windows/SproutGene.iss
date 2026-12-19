; The accepted application is never rebuilt by the installer pipeline.
#define Product "SproutGene"
#define ProductId "SproutGene.Windows.x64"
#define ProgId "SproutGene.Project.1"
#ifdef UpgradeFixture
  #define BuildVersion "0.3.0.0"
  #define OutputName "UpgradeFixture"
#else
  #define BuildVersion "0.3.0.2"
  #define OutputName "SproutGene-0.3.0-Windows-x64-Setup"
#endif

[Setup]
AppId={#ProductId}
AppName={#Product}
AppVersion={#BuildVersion}
AppVerName=SproutGene 0.3.0 (Windows x64 Preview)
AppPublisher=SproutGene
AppPublisherURL=https://github.com/zhajiecn/SproutGene
VersionInfoVersion={#BuildVersion}
VersionInfoDescription=SproutGene Windows x64 Preview
OutputDir={#Stage}\output
OutputBaseFilename={#OutputName}
SetupIconFile={#Stage}\SproutGene.ico
UninstallDisplayIcon={app}\SproutGene.exe
PrivilegesRequired=lowest
ArchitecturesAllowed=x64os
ArchitecturesInstallIn64BitMode=x64os
MinVersion=10.0.22000
DefaultDirName={localappdata}\Programs\SproutGene
DisableDirPage=yes
DisableProgramGroupPage=yes
WizardStyle=modern
Compression=lzma2/fast
SolidCompression=yes
ChangesAssociations=yes
CloseApplications=no
RestartApplications=no
UsePreviousAppDir=yes
UsePreviousTasks=yes
ShowLanguageDialog=yes

[Languages]
Name: "zhcn"; MessagesFile: "{#Stage}\ChineseSimplified.isl"
Name: "en"; MessagesFile: "compiler:Default.isl"

[CustomMessages]
zhcn.ProjectTask=使用 SproutGene 打开 .sgene 项目（保留已有默认应用）
en.ProjectTask=Open .sgene projects with SproutGene (preserve existing defaults)
zhcn.Busy=请保存项目并退出 SproutGene 后重试。安装程序不会强制关闭窗口。
en.Busy=Please save your work and exit SproutGene before retrying.
zhcn.Occupied=此目录已包含其他文件或已有不同的安装目录。请保留原文件并检查安装位置。
en.Occupied=This folder contains other files or an installation already exists elsewhere. Check the installation location.

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; Flags: unchecked
Name: "associate"; Description: "{cm:ProjectTask}"; Flags: unchecked

[Files]
Source: "{#Stage}\input\SproutGene\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs
Source: "Installation.txt"; DestDir: "{app}"; Flags: ignoreversion

[InstallDelete]
Type: files; Name: "{userdesktop}\SproutGene.lnk"; Tasks: not desktopicon; Check: OwnDesktopLink

[Icons]
Name: "{userprograms}\SproutGene"; Filename: "{app}\SproutGene.exe"; WorkingDir: "{app}"
Name: "{userdesktop}\SproutGene"; Filename: "{app}\SproutGene.exe"; WorkingDir: "{app}"; Tasks: desktopicon

[Registry]
Root: HKCU; Subkey: "Software\SproutGene\WindowsSetup"; ValueType: string; ValueName: "InstallDir"; ValueData: "{app}"; Flags: uninsdeletevalue uninsdeletekeyifempty
Root: HKCU; Subkey: "Software\Classes\{#ProgId}"; ValueType: string; ValueData: "SproutGene Project"; Flags: uninsdeletekey; Tasks: associate
Root: HKCU; Subkey: "Software\Classes\{#ProgId}\DefaultIcon"; ValueType: string; ValueData: """{app}\SproutGene.exe"",0"; Tasks: associate
Root: HKCU; Subkey: "Software\Classes\{#ProgId}\shell\open\command"; ValueType: string; ValueData: """{app}\SproutGene.exe"" ""%1"""; Tasks: associate
Root: HKCU; Subkey: "Software\Classes\.sgene\OpenWithProgids"; ValueType: string; ValueData: ""; ValueName: "{#ProgId}"; Flags: uninsdeletevalue uninsdeletekeyifempty; Tasks: associate
Root: HKCU; Subkey: "Software\Classes\.sgene"; ValueType: string; ValueData: "{#ProgId}"; Tasks: associate; Check: NoExistingHandler

[Run]
Filename: "{app}\SproutGene.exe"; Description: "{cm:LaunchProgram,SproutGene}"; Flags: nowait postinstall skipifsilent unchecked

[Code]
const
  ExtensionKey = 'Software\Classes\.sgene';
  ProjectId = '{#ProgId}';

function OwnDesktopLink: Boolean;
var
  FileName: String;
  Shell, Link: Variant;
begin
  Result := False;
  FileName := ExpandConstant('{userdesktop}\SproutGene.lnk');
  if FileExists(FileName) then
    try
      Shell := CreateOleObject('Shell.Application');
      Link := Shell.NameSpace(ExpandConstant('{userdesktop}')).ParseName('SproutGene.lnk').GetLink;
      Result := CompareText(Link.Path, ExpandConstant('{app}\SproutGene.exe')) = 0;
    except
      Result := False;
    end;
end;

function NoExistingHandler: Boolean;
var
  Handler: String;
begin
  Result := not RegKeyExists(HKCU, 'Software\Microsoft\Windows\CurrentVersion\Explorer\FileExts\.sgene\UserChoice')
    and not (RegQueryStringValue(HKCR, '.sgene', '', Handler) and (Handler <> ''));
end;

procedure RemoveDefaultIfOwned;
var
  Handler: String;
begin
  if RegQueryStringValue(HKCU, ExtensionKey, '', Handler) and (Handler = ProjectId) then
    RegDeleteValue(HKCU, ExtensionKey, '');
  RegDeleteKeyIfEmpty(HKCU, ExtensionKey);
end;

function FileBusy(RelativePath: String): Boolean;
var
  ExePath: String;
  Stream: TFileStream;
  Attempt: Integer;
begin
  Result := False;
  ExePath := AddBackslash(ExpandConstant('{app}')) + RelativePath;
  if not FileExists(ExePath) then Exit;
  { A scanner or a child exiting after the last window may briefly own the file. }
  for Attempt := 1 to 12 do begin
    try
      Stream := TFileStream.Create(ExePath, $12);
      Stream.Free;
      Exit;
    except
      Log('Lock check ' + RelativePath + ' ' + IntToStr(Attempt) + ': ' + GetExceptionMessage);
    end;
    Sleep(250);
  end;
  Result := True;
end;

function AppBusy: Boolean;
begin
  Result := FileBusy('SproutGene.exe')
    or FileBusy('_internal\primer3_engine\bin\primer3_core.exe')
    or FileBusy('_internal\primer3_engine\bin\primer3_seqtm.exe')
    or FileBusy('_internal\primer3_engine\bin\ntthal.exe')
    or FileBusy('_internal\sproutgene\core\native\sanger_scores.dll');
end;

function HasFiles(Dir: String): Boolean;
var
  Entry: TFindRec;
begin
  Result := False;
  if FindFirst(AddBackslash(Dir) + '*', Entry) then
    try
      repeat
        if (Entry.Name <> '.') and (Entry.Name <> '..') then begin
          Result := True;
          Break;
        end;
      until not FindNext(Entry);
    finally
      FindClose(Entry);
    end;
end;

function PrepareToInstall(var NeedsRestart: Boolean): String;
var
  Previous, Target: String;
begin
  Result := '';
  Target := ExpandConstant('{app}');
  if RegQueryStringValue(HKCU, 'Software\SproutGene\WindowsSetup', 'InstallDir', Previous) then begin
    if CompareText(Previous, Target) <> 0 then
      Result := CustomMessage('Occupied');
  end else if HasFiles(Target) then
    Result := CustomMessage('Occupied');
  if (Result = '') and AppBusy then
    Result := CustomMessage('Busy');
end;

function InitializeUninstall: Boolean;
begin
  Result := not AppBusy;
  if not Result then
    SuppressibleMsgBox(CustomMessage('Busy'), mbError, MB_OK, IDOK);
end;

procedure RemoveOldFile(Name, Digest: String);
var
  OldPath: String;
begin
  OldPath := ExpandConstant('{app}\_internal\') + Name;
  if FileExists(OldPath) then
    try
      if CompareText(GetSHA256OfFile(OldPath), Digest) = 0 then
        if not DeleteFile(OldPath) then
          Log('Could not retire ' + Name);
    except
      Log('Preserving unreadable file ' + Name);
    end;
end;

procedure RetirePreviousBinaries;
begin
#include "retired-0301.iss"
#include "retired-tk-0301.iss"
end;

procedure CurStepChanged(CurStep: TSetupStep);
begin
  if CurStep = ssPostInstall then
    RetirePreviousBinaries;
  if (CurStep = ssPostInstall) and not WizardIsTaskSelected('associate') then begin
    if RegValueExists(HKCU, ExtensionKey + '\OpenWithProgids', ProjectId) then begin
      RemoveDefaultIfOwned;
      RegDeleteValue(HKCU, ExtensionKey + '\OpenWithProgids', ProjectId);
      RegDeleteKeyIfEmpty(HKCU, ExtensionKey + '\OpenWithProgids');
      RegDeleteKeyIfEmpty(HKCU, ExtensionKey);
      RegDeleteKeyIncludingSubkeys(HKCU, 'Software\Classes\' + ProjectId);
    end;
  end;
end;

procedure CurUninstallStepChanged(CurUninstallStep: TUninstallStep);
begin
  if CurUninstallStep = usUninstall then
    RemoveDefaultIfOwned;
  if CurUninstallStep = usPostUninstall then
    RegDeleteKeyIfEmpty(HKCU, ExtensionKey);
end;
