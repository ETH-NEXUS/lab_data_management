import { computed, ref, watch, type ComputedRef } from 'vue'
import { useQueryClient } from '@tanstack/vue-query'
import { useInventoryMaterialStore } from '~/stores/inventory/InventoryMaterialStore'
import { INVENTORY_MATERIALS_QUERY_KEY } from '~/types/inventory'
import { getErrorMessage } from '~/utils/errors'
import {
  buildEmptyNewMaterialDraft,
  buildNewMaterialPayload,
  getNewMaterialValidationMessages,
  isReagentItemTypeName,
  type NewMaterialDraft,
} from './inventoryNewMaterial.utils'

type UseInventoryAddItemNewMaterialParams = {
  // True while the add-item window is open.
  open: ComputedRef<boolean>
  // Item type chosen in step 1 of the form, e.g. `3`. `0` = none.
  itemTypeId: ComputedRef<number>
  // Name of that item type, e.g. `'tip box'`. `''` = none.
  itemTypeName: ComputedRef<string>
  // Material selected in the form, e.g. `12`. `0` = none.
  selectedMaterialId: ComputedRef<number>
  // Called with the id of the new material, so the form can select it.
  onCreated: (materialId: number) => void
}

/**
 * Creating a new material from the add-item window.
 *
 * The user types a name that is not in the list and chooses "Create". A small panel
 * then asks for the unit. The material is created right away and selected in the form,
 * so the rest of the form works the same as for a material that already existed.
 */
export const useInventoryAddItemNewMaterial = ({
  open,
  itemTypeId,
  itemTypeName,
  selectedMaterialId,
  onCreated,
}: UseInventoryAddItemNewMaterialParams) => {
  const toast = useToast()
  const queryClient = useQueryClient()
  const inventoryMaterialStore = useInventoryMaterialStore()

  const isPanelOpen = ref(false)
  const draft = ref<NewMaterialDraft>(buildEmptyNewMaterialDraft())

  const isReagent = computed<boolean>(() => isReagentItemTypeName(itemTypeName.value))

  const validationMessages = computed<string[]>(() => {
    return getNewMaterialValidationMessages(draft.value, isReagent.value)
  })

  const isCreating = computed<boolean>(() => inventoryMaterialStore.isCreatingMaterial)

  const isCreateDisabled = computed<boolean>(() => {
    return isCreating.value || validationMessages.value.length > 0
  })

  // Opens the panel with the name the user typed into the material field.
  const openPanel = (typedName: string): void => {
    draft.value = { ...buildEmptyNewMaterialDraft(), name: typedName.trim() }
    isPanelOpen.value = true
  }

  const closePanel = (): void => {
    isPanelOpen.value = false
    draft.value = buildEmptyNewMaterialDraft()
  }

  const createMaterial = async (): Promise<void> => {
    if (isCreateDisabled.value) {
      return
    }

    const payload = buildNewMaterialPayload(draft.value, itemTypeId.value, isReagent.value)
    if (!payload) {
      return
    }

    try {
      const createdMaterial = await inventoryMaterialStore.createMaterial(payload)
      // The material list has to contain the new material before the form selects it,
      // otherwise the material field could not show its name.
      await queryClient.invalidateQueries({ queryKey: INVENTORY_MATERIALS_QUERY_KEY })

      closePanel()
      onCreated(createdMaterial.id)

      toast.add({
        title: 'Material created',
        description: 'Now choose its stock unit and complete the item.',
        color: 'success',
        duration: 3500,
      })
    } catch (err: unknown) {
      toast.add({
        title: 'Failed to create material',
        description: getErrorMessage(err),
        color: 'error',
        duration: 4000,
      })
    }
  }

  // The panel belongs to one item type and one "nothing selected yet" moment:
  // it is closed when the window is opened again, when the item type changes,
  // and when the user picks an existing material instead.
  watch(open, closePanel)
  watch(itemTypeId, closePanel)
  watch(selectedMaterialId, (nextMaterialId) => {
    if (nextMaterialId > 0) {
      closePanel()
    }
  })

  return {
    isPanelOpen,
    draft,
    isReagent,
    validationMessages,
    isCreating,
    isCreateDisabled,
    openPanel,
    closePanel,
    createMaterial,
  }
}
