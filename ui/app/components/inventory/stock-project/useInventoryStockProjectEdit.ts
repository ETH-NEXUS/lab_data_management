import { computed, ref, watch } from 'vue'
import { useQueryClient } from '@tanstack/vue-query'
import { useInventoryStockStore } from '~/stores/inventory/InventoryStock'
import {
  INVENTORY_STOCK_PAGES_QUERY_KEY,
  INVENTORY_STOCKS_QUERY_KEY,
  type InventoryStockListItem,
} from '~/types/inventory'
import { getErrorMessage } from '~/utils/errors'
import { parseProjectIdText, toProjectIdText } from '~/utils/inventoryStockProject'

type ProjectEditProps = {
  open: boolean
  stock: InventoryStockListItem | null
}

/**
 * Holds the "Project" form of the stock details panel and saves the chosen
 * project to the stock entry. Choosing "No project" removes the project.
 */
export const useInventoryStockProjectEdit = (props: Readonly<ProjectEditProps>) => {
  const toast = useToast()
  const queryClient = useQueryClient()
  const inventoryStockStore = useInventoryStockStore()

  const isEditingProject = ref(false)
  const isSavingProject = ref(false)
  // Example: `'4'` (project 4), `''` (no project).
  const selectedProjectId = ref('')

  const isProjectSaveDisabled = computed<boolean>(() => {
    const stock = props.stock
    if (!stock || isSavingProject.value) {
      return true
    }

    // Nothing to save while the form still shows the project the entry already has.
    return parseProjectIdText(selectedProjectId.value) === (stock.project?.id ?? null)
  })

  const resetDraft = (): void => {
    selectedProjectId.value = toProjectIdText(props.stock?.project)
  }

  const openProjectMode = (): void => {
    if (!props.stock) return
    resetDraft()
    isEditingProject.value = true
  }

  const cancelProjectMode = (): void => {
    if (isSavingProject.value) return
    isEditingProject.value = false
    resetDraft()
  }

  const saveProject = async (): Promise<void> => {
    const stock = props.stock
    if (!stock) return

    const nextProjectId = parseProjectIdText(selectedProjectId.value)

    isSavingProject.value = true
    try {
      await inventoryStockStore.updateStock(stock.id, { project_id: nextProjectId })
      await queryClient.invalidateQueries({ queryKey: INVENTORY_STOCKS_QUERY_KEY })
      await queryClient.invalidateQueries({ queryKey: INVENTORY_STOCK_PAGES_QUERY_KEY })
      isEditingProject.value = false
      toast.add({
        title: nextProjectId === null ? 'Project removed' : 'Project updated',
        color: 'success',
        duration: 2500,
      })
    } catch (err: unknown) {
      toast.add({
        title: 'Failed to update project',
        description: getErrorMessage(err),
        color: 'error',
        duration: 4000,
      })
    } finally {
      isSavingProject.value = false
    }
  }

  watch(
    () => props.stock,
    () => !isEditingProject.value && resetDraft(),
    { immediate: true },
  )
  watch(
    () => props.open,
    (isOpen) => isOpen && cancelProjectMode(),
  )

  return {
    isEditingProject,
    isSavingProject,
    selectedProjectId,
    isProjectSaveDisabled,
    openProjectMode,
    cancelProjectMode,
    saveProject,
  }
}
