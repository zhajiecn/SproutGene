; The accepted application is never rebuilt by the installer pipeline.
#define Product "SproutGene"
#define ProductId "SproutGene.Windows.x64"
#define ProgId "SproutGene.Project.1"
#ifdef UpgradeFixture
  #define BuildVersion "0.3.0.0"
  #define OutputName "UpgradeFixture"
#else
  #define BuildVersion "0.3.0.3"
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
DisableDirPage=auto
AppendDefaultDirName=yes
DisableReadyPage=no
AlwaysShowDirOnReadyPage=yes
AllowRootDirectory=no
AllowUNCPath=no
AllowNetworkDrive=no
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
zhcn.Occupied=所选文件夹已有其他文件。请选择空文件夹，或新建一个独立文件夹。
en.Occupied=This folder is not empty. Choose an empty folder or create a dedicated folder.
zhcn.LocalOnly=请选择本机固定磁盘上的独立文件夹。请勿使用磁盘根目录、系统目录、网络路径或目录链接。
en.LocalOnly=Choose a dedicated folder on a local fixed drive. Avoid drive roots, system directories, network paths and linked folders.
zhcn.NoAccess=当前账户无法访问或写入该文件夹。请更换安装位置或检查权限。
en.NoAccess=Cannot read or write this folder. Choose a writable location or check permissions.
zhcn.TooLong=完整安装路径过长。请选择更短的目录，例如 D:\Apps\SproutGene。
en.TooLong=The installed file paths would be too long. Choose a shorter folder such as D:\Apps\SproutGene.
zhcn.NoSpace=安装位置的磁盘空间不足。请释放空间或选择其他位置。
en.NoSpace=Insufficient free space. Free some space or choose another location.
zhcn.BrokenRecord=原安装记录不完整或不一致。请检查原安装位置或通过 Windows 设置修复或卸载旧版。
en.BrokenRecord=Installation records are missing or inconsistent. Check the previous location or repair or uninstall the previous copy.
zhcn.MissingInstall=找不到原安装目录或卸载程序。请确认原磁盘已连接且盘符未变。
en.MissingInstall=The previous folder or uninstaller is missing. Reconnect the original drive and check its drive letter.
zhcn.MoveInstall=已安装 SproutGene，将在原位置更新。如需更改位置，请取消安装，备份项目并卸载旧版后重新安装。
en.MoveInstall=SproutGene will be updated in its current folder. To move it, cancel Setup, back up projects, uninstall and reinstall.

zhcn.NestedDir=安装位置中连续出现两个 SproutGene 文件夹。确认保留这两层目录吗？选择“否”可返回修改。
en.NestedDir=The path contains two consecutive SproutGene folders. Keep both levels? Choose No to edit the path.

[Messages]
zhcn.SelectDirBrowseLabel=点击“浏览”选择上级文件夹，或输入完整的安装路径。请选择独立的空文件夹。
en.SelectDirBrowseLabel=Browse for a parent folder or enter the full installation path. Choose a separate empty folder.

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

#include "directory.iss"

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
