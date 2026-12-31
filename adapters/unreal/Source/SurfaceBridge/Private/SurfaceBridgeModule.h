#pragma once
#include "Modules/ModuleManager.h"

class FSurfaceBridgeModule final : public IModuleInterface
{
public:
    void StartupModule() override;
    void ShutdownModule() override;
    static bool IsReady();
private:
    void* Library = nullptr;
};
